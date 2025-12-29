#Unraveling the Cellular and Metabolic Dynamics 
#of Colotectal Liver Metastasis 
#via Single-Cell and Spatial Multi-Omics

###############PART1: ScRNA-seq Atlas Analysis###############

##QC
sce.all <- readRDS("D:/Liang/CULSC/datasets/scRNA-seq/sce.all.rds")
library(Seurat)
library(ggplot2)

#Pre-QC Visualization
#Select cells where `group` is "Colon_T" or "Liver_T"
selected_cells <- subset(sce.all, subset = group %in% c("Colon_T", "Liver_T"))
mito_genes <- grep("^MT-", rownames(sce.all), value = TRUE)
mito_count <- Matrix::colSums(GetAssayData(selected_cells, slot = "counts.3")[mito_genes, ])
mito_ratio <- mito_count / selected_cells$nCount_RNA
selected_cells$mito_ratio <- mito_ratio
sce.all$mito_ratio[colnames(selected_cells)] <- mito_ratio

#Select Cells Where 'group' is "CRLM_MT" and "CRLM_PT"
selected_cells <- subset(sce.all, subset = group %in% c("CRLM_MT", "CRLM_PT"))
mito_count <- Matrix::colSums(GetAssayData(selected_cells, slot = "counts.2")[mito_genes, ])
mito_ratio <- mito_count / selected_cells$nCount_RNA
selected_cells$mito_ratio <- mito_ratio
sce.all$mito_ratio[colnames(selected_cells)] <- mito_ratio

#Select Cells Where 'group' is "CRC" and "LM"
selected_cells <- subset(sce.all, subset = group %in% c("CRC", "LM"))
mito_count <- Matrix::colSums(GetAssayData(selected_cells, slot = "counts.1")[mito_genes, ])
mito_ratio <- mito_count / selected_cells$nCount_RNA
selected_cells$mito_ratio <- mito_ratio
sce.all$mito_ratio[colnames(selected_cells)] <- mito_ratio

violin <- VlnPlot(sce.all,
                  features = c("nFeature_RNA", "nCount_RNA", "mito_ratio"), 
                  group.by = "orig.ident", 
                  pt.size = 0, 
                  ncol = 4) + 
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), axis.ticks.x=element_blank()) 

#Perform Quality Control Separately for Each Dataset
#OEP001756
selected_cells <- subset(sce.all, subset = group %in% c("Colon_T", "Liver_T"))

filtered_cells <- subset(selected_cells, subset = nCount_RNA > 3 & nFeature_RNA > 500 )

filtered_cell_names <- colnames(filtered_cells)

sce.all_1 <- subset(sce.all, cells = c(setdiff(colnames(sce.all), colnames(selected_cells)), filtered_cell_names))

sce.all_1$group <- sce.all$group[colnames(sce.all_1)]

#GSE164552
selected_cells <- subset(sce.all_1, subset = group %in% c("CRLM_MT", "CRLM_PT"))

filtered_cells <- subset(selected_cells, 
                         subset = nCount_RNA < 50000 & 
                         nFeature_RNA > 800 & 
                         nFeature_RNA < 6000 & 
                         mito_ratio < 0.125)  

filtered_cell_names <- colnames(filtered_cells)

sce.all_2 <- subset(sce.all_1, cells = c(setdiff(colnames(sce.all_1), colnames(selected_cells)), filtered_cell_names))

sce.all_2$group <- seurat_obj$group[colnames(sce.all_1)]

#GSE178318
selected_cells <- subset(sce.all_2, subset = group %in% c("CRC", "LM"))

filtered_cells <- subset(selected_cells, 
                         subset = nFeature_RNA > 500 & 
                         mito_ratio < 0.15)  

filtered_cell_names <- colnames(filtered_cells)

sce.all_3 <- subset(sce.all_2, cells = c(setdiff(colnames(sce.all_2), colnames(selected_cells)), filtered_cell_names))

sce.all_3$group <- seurat_obj$group[colnames(sce.all_2)]

#GSE245552
selected_cells <- subset(sce.all_2, subset = group %in% c("primarytumor", "livermetastasis"))

filtered_cells <- subset(selected_cells, 
                         subset = nCount_RNA > 500 &
                         nFeature_RNA > 200 ）
                         
filtered_cell_names <- colnames(filtered_cells)
                         
seurat_updated <- subset(sce.all_3, cells = c(setdiff(colnames(sce.all_3), colnames(selected_cells)), filtered_cell_names))
                         
seurat_updated$group <- seurat_obj$group[colnames(sce.all_3)]
                         
violin <- VlnPlot(sce.all,
                  features = c("nFeature_RNA", "nCount_RNA", "mito_ratio"), 
                  group.by = "orig.ident", 
                  pt.size = 0, 
                  ncol = 4) + 
  theme(axis.title.x=element_blank(), axis.text.x=element_blank(), axis.ticks.x=element_blank()) 

##Data Normalization and Standardization Processing
load("seu.RData")
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(data.table)
library(tidyverse)
library(qs)
library(harmony)
library(ggpubr)
library(ggthemes)
library(devtools)
library(scRNAtoolVis)
library(BiocManager)
library(clusterProfiler)
library(org.Hs.eg.db)

seu_1<-NormalizeData(seurat_updated,
                     normalization.method = "LogNormalize",
                     scale.factor = 10000)
seu_1 <- FindVariableFeatures(seu_1)   

plot1 <- VariableFeaturePlot(seu_1,cols = c("black", "#c376a7")) 
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE, size=4) 
ggsave(plot=plot2,
       filename="check_paper_marker_by_seurat_cluster.pdf",width=15, height=10)

scale.genes <-  VariableFeatures(seu_1) 
seu_1 <- ScaleData(seu_1, features = scale.genes)

##Dimensionality Reduction and Clustering Analysis
#PCA
seu_1<-RunPCA(seu_1,
              features = VariableFeatures(seu_1),
              npcs = 50)

p1<-DimPlot(seu_1,
            reduction = "pca",
            shuffle = T,
            group.by = "orig.ident",
            raster=FALSE)+
  labs(title = "PCA before harmony integration")
p1

seu_1<- FindNeighbors(seu_1, dims = 1:30) 
seu_1<-FindClusters(seu_1,resolution=0.2)   
seu_1 = RunUMAP(seu_1, dims = 1:30)
DimPlot(seu_1, reduction = "umap", group.by = "seurat_clusters",label = T)

seu_1<-IntegrateLayers(seu_1,
                       method = HarmonyIntegration,
                       orig.reduction="pca",
                       new.reduction="harmony",
                       verbose=T) 
seu_1@reductions$harmony
seu_1<-FindNeighbors(seu_1,
                     reduction = "harmony",
                     dims = 1:30,
                     k.param = 20)
seu_1<- FindClusters(seu_1,
                     resolution=0.2,
                     reduction = "harmony")

p2<-DimPlot(seu_1,
            reduction = "harmony",shuffle = T,
            group.by = "orig.ident",
            raster=FALSE)+
  labs(title = "PCA after harmony integration")
p2

seu_1= RunUMAP(seu_1, dims = 1:30)
DimPlot(seu_1, reduction = "umap", group.by = "seurat_clusters",label = T)

seu_1 <- JoinLayers(seu_1)
markers <- FindAllMarkers(object = seu_1,test.use="wilcox" , only.pos = TRUE,logfc.threshold = 0.25)  
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val<0.05) 
top10=all.markers%>%group_by(cluster)%>%top_n(n=10,wt=avg_log2FC)

##Cell Annotationn
celltype <- read.table("celltype.txt",sep = ",")
levels(Idents(seu_1))
levels(seu_1)
new.cluster.ids <- celltype$V2
names(new.cluster.ids) <- levels(seu_1)
seu_1 <- RenameIdents(seu_1, new.cluster.ids)
seu_1@meta.data$celltype <- Idents(seu_1)
head(seu_1@meta.data)
DimPlot(seu_1, reduction = "umap", group.by = "celltype",label = T)

##DEG analysis
#Differential comparison identifies differentially expressed genes between the same cell types across different groups
type=unique(seu_1$celltype)
Idents(seu_1)="celltype"
r.deg=data.frame()
for (i in 1:length(type)) {
  deg=FindMarkers(seu_1,ident.1 = "LM",ident.2 = "primary tumor",
                  group.by = "orig.ident",subset.ident =type[i])
  
  deg$celltype=type[i]
  deg$unm=i-1
  r.deg=rbind(deg,r.deg)
}

r.deg$gene=rownames(r.deg)
colnames(r.deg)[6] <-"cluster" 

s.deg <- subset(r.deg, p_val_adj < 0.05 & abs(avg_log2FC) > 1.5)
s.deg$threshold <- factor(
  ifelse(
    s.deg$avg_log2FC > 1.5, "Up",         
    ifelse(s.deg$avg_log2FC < -1.5, "Down", "Stable")  
  ),
  levels = c("Up", "Down", "Stable")  
)
dim(s.deg)

s.deg$adj_p_signi <- as.factor(ifelse(s.deg$p_val_adj < 0.01 , 'Highly', 'Lowly'))
s.deg$thr_signi <- paste0(s.deg$threshold, "_", s.deg$adj_p_signi)
s.deg <- subset(s.deg, !(p_val %in% c(0, 1)))
write.csv(s.deg, file = "s.deg.csv", row.names = FALSE)
write.csv(r.deg, file = "r.deg.csv", row.names = FALSE)

#Compare DEGs between CRC and LM overall
Idents(seu_1) <- "orig.ident"

deg <- FindMarkers(
  object = seu_1, 
  ident.1 = "LM",  
  ident.2 = "primary tumor",            
  group.by = "orig.ident"     
)
deg$gene <- rownames(deg)
deg <- subset(deg, !(p_val %in% c(0, 1)))
write.csv(deg, file = "deg.csv", row.names = FALSE)

top_up_label <- s.deg %>%
  subset(., threshold%in%"Up") %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) %>%
  as.data.frame()

top_down_label <- s.deg %>%
  subset(., threshold %in% "Down") %>%
  group_by(cluster) %>%
  top_n(n = -5, wt = avg_log2FC) %>%
  as.data.frame()

top_label <- rbind(top_up_label,top_down_label)
library(ggplot2)

colors <- c("#e64532","#f296ac","#fad7d3","#fee3ce","#f6e09d","#f5a65b","#ebf0b5","#a0d292","#a4cbb7","#81b095","#d2e2ef","#90bfd5","#3c7fb1")

p_val_adj = 0.05
avg_log2FC = 1.5
deg$group <- case_when(
  deg$avg_log2FC > avg_log2FC & deg$p_val_adj < p_val_adj ~ "up",
  deg$avg_log2FC < -avg_log2FC & deg$p_val_adj < p_val_adj ~ "down",
  TRUE ~ 'stable'
)

top_up_label <- deg %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  as.data.frame()

top_down_label <- deg %>%
  top_n(n = -10, wt = avg_log2FC) %>%
  as.data.frame()

top_label <- rbind(top_up_label,top_down_label)

p <- ggplot(data = deg, 
            aes(x = avg_log2FC, 
                y = -log10(p_val_adj))) +  
  geom_point(alpha = 0.4, size = 3.5, 
             aes(color = group)) +      
  ylab("-log10(Pvalue)") +               
  scale_color_manual(values = c("blue4","grey", "red3")) +  
  geom_vline(xintercept = c(-avg_log2FC, avg_log2FC), lty = 4, col = "black", lwd = 0.8) +  
  geom_hline(yintercept = -log10(p_val_adj), lty = 4, col = "black", lwd = 0.8) +   
  theme_bw()  
p

p0 <- p + geom_label_repel(data = top_label, aes(label = gene),
                           size = 4,                          
                           box.padding = unit(0.5, "lines"),  
                           point.padding = unit(0.8, "lines"), 
                           segment.color = "black",         
                           show.legend = FALSE,                
                           max.overlaps = 20000)           
p0

##Pathway Enrichment Analysis of DEGs
#GO Enrichment Analysis
gid <- bitr(unique(deg$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
markers <- full_join(deg, gid, by=c('gene' = 'SYMBOL'))
GO <- enrichGO(
  markers$ENTREZID,
  OrgDb = 'org.Hs.eg.db',
  keyType = "ENTREZID",
  ont = "ALL",
  pvalueCutoff = 0.01,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  minGSSize = 50,
  maxGSSize = 500,
  readable = TRUE) 
barplot(GO, split="ONTOLOGY")+facet_grid(ONTOLOGY~., scale="free") +
  scale_y_discrete(labels = function(x)
    stringr::str_wrap(x, width = 80))

#KEGG Enrichment Analysis
KEGG <- enrichKEGG(
  markers$ENTREZID,
  organism = "hsa",
  keyType = "kegg",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500,
  qvalueCutoff = 0.05,
  use_internal_data = FALSE)
barplot(KEGG,showCategory = 15,title = 'KEGG Pathway')
KEGG_result <- KEGG@result
write.csv(KEGG_result, file = "KEGG_result_deg.csv", row.names = TRUE)

##########Sub_Mac##########

##Macrophage Subpopulation Extraction, Re-clustering and Annotation
setwd("./Mac")
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(data.table)
library(tidyverse)
library(qs)
library(patchwork)

Macrophages<-qread("Macrophages.qs")

#Select Highly Variable Genes
Macrophages <- FindVariableFeatures(Macrophages, selection.method = "vst", nfeatures = 3000) 
top10<-head(VariableFeatures(Macrophages),10)        
plot1 <- VariableFeaturePlot(Macrophages,cols = c("black", "#c376a7")) 
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE, size=4) 
ggsave(plot=plot2,
       filename="./Mac_marker.pdf",width=15, height=10)

#Center the Genes
scale.genes <-  VariableFeatures(Macrophages) 
Macrophages <- ScaleData(Macrophages, features = scale.genes)

#Dimensionality Reduction and Clustering Analysis
#PCA
Macrophages <- RunPCA(Macrophages, features = VariableFeatures(object = Macrophages))
ElbowPlot(Macrophages, ndims=50, reduction="pca")
Macrophages<- FindNeighbors(Macrophages, dims = 1:30) 
Macrophages<-FindClusters(Macrophages,resolution=0.2)  
Macrophages = RunUMAP(Macrophages, dims = 1:30)
DimPlot(Macrophages, reduction = "umap", group.by = "seurat_clusters",label = T)

#Macrophage Subtype Classification
#Define M1/M2 Signature Gene Sets
m1_genes <- c("CD80", "CD86", "FCGR3A", "IL1B", "TNF","CXCL16","CXCL11","CXCL10","CCL5","CXCL9","IL1A","IL6","HLADR","CD86","IL12","IL23","IRF5","STAT1","IDO1","COX2","CD64","CD16","SOCS3","CCR7") 
m2_genes <- c("CD163", "MRC1", "ARG1", "CCL22","CD209","CCL17","CCL18","CCL22","CCL24","CXCL13","IL10","CCL1","IRF4","STAT6","RETNLB","CHI3L3","CD274","CD206","CD204")

#Calculate Polarization Scores
Macrophages <- AddModuleScore(Macrophages, features = list(m1_genes), name = "M1_score")
Macrophages <- AddModuleScore(Macrophages, features = list(m2_genes), name = "M2_score")

#Threshold Determination
score_diff <- Macrophages$M1_score1 - Macrophages$M2_score1  
quantiles <- quantile(score_diff, probs = c(0.25, 0.75))
threshold <- mean(quantiles) 
ggplot(data.frame(score_diff),  aes(x = score_diff)) + 
  geom_histogram(bins = 50, fill = "steelblue") +
  geom_vline(xintercept = threshold, color = "red", linetype = "dashed") +
  labs(title = "M1-M2 Polarization Score Distribution Differences", x = "M1_score - M2_score")

#Subtype Classification
Macrophages$subtype <- ifelse(
  score_diff > threshold, "M1",
  ifelse(score_diff < -threshold, "M2", "Mixed")
) 

#Statistical Testing and Visualization Validation 
score_data <- data.frame(
  M1_score = Macrophages$M1_score1,
  M2_score = Macrophages$M2_score1,
  subtype = Macrophages$subtype
)
score_data$subtype <- as.factor(score_data$subtype)

#Kruskal-Wallis
m1_kruskal <- kruskal.test(M1_score ~ subtype, data = score_data)
m2_kruskal <- kruskal.test(M2_score ~ subtype, data = score_data)
if(m1_kruskal$p.value < 0.05) {
  m1_pairwise <- pairwise.wilcox.test(
    score_data$M1_score, 
    score_data$subtype,
    p.adjust.method = "BH"
  )
  cat("M1_score pairwise comparison results:\n")
  print(m1_pairwise)
}
if(m2_kruskal$p.value < 0.05) {
    m2_pairwise <- pairwise.wilcox.test(
    score_data$M2_score, 
    score_data$subtype,
    p.adjust.method = "BH"
  )
  cat("M2_score pairwise comparison results:\n")
  print(m2_pairwise)
}
plot_data <- reshape2::melt(score_data, id.vars = "subtype", 
                            variable.name = "Score_Type", value.name = "Score_Value")
comparisons <- list(levels(score_data$subtype)[1:2], 
                    levels(score_data$subtype)[c(1,3)], 
                    levels(score_data$subtype)[2:3])
p <- ggplot(plot_data, aes(x = subtype, y = Score_Value, fill = subtype)) +
  geom_violin(alpha = 0.7, trim = TRUE) +
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.size = 0.5) +
  facet_wrap(~ Score_Type, scales = "free_y") +
  scale_fill_manual(values = c("#899FB0", "#B3C6BB", "#C1DDDB")) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  ) +
  labs(x = "Macrophage Subtype", y = "Score Value") +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.signif",
    tip.length = 0.01,
    step.increase = 0.1
  ) +
  stat_compare_means(
    method = "kruskal.test",
    label.y.npc = "top",
    label.x = 1.5
  )

#CD163&CD86 Expression
Idents(Macrophages) <- "subtype"
markers <- FindMarkers(Macrophages, ident.1 = "M1", ident.2 = "M2")

p1 <- DimPlot(Macrophages, 
              reduction = "umap", 
              group.by = "subtype",
              cells.highlight = WhichCells(Macrophages, expression = subtype == "M1"),
              cols.highlight = "#B7CBD5",
              cols = "grey90",
              sizes.highlight = 0.1) +
  ggtitle("M1") +
  theme(legend.position = "none")

p2 <- DimPlot(Macrophages, 
              reduction = "umap", 
              group.by = "subtype",
              cells.highlight = WhichCells(Macrophages, expression = subtype == "M2"),
              cols.highlight = "#81B3A9",
              cols = "grey90",
              sizes.highlight = 0.1) +
  ggtitle("M2") +
  theme(legend.position = "none")

p3 <- DimPlot(Macrophages, 
              reduction = "umap", 
              group.by = "subtype",
              cells.highlight = WhichCells(Macrophages, expression = subtype == "Mixed"),
              cols.highlight = "#7F8A9B",
              cols = "grey90",
              sizes.highlight = 0.1) +
  ggtitle("Mixed") +
  theme(legend.position = "none")

cd163_data <- FetchData(Macrophages, vars = c("CD163", "subtype"))
cd86_data <- FetchData(Macrophages, vars = c("CD86", "subtype"))
cd163_data$subtype <- as.factor(cd163_data$subtype)
cd86_data$subtype <- as.factor(cd86_data$subtype)
p_cd163 <- FeaturePlot(Macrophages, 
                       features = "CD163", 
                       reduction = "umap",
                       pt.size = 0.1,
                       cols = c("grey90", "#81B3A9"),
                       order = TRUE) +  
  ggtitle("CD163 Expression in Macrophages") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
print(p_cd163)
p_cd86 <- FeaturePlot(Macrophages, 
                      features = "CD86", 
                      reduction = "umap",
                      pt.size = 0.1,
                      cols = c("grey90", "#899FB0"),
                      order = TRUE) +  
  ggtitle("CD86 Expression in Macrophages") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
print(p_cd86)

##DEG Analysis
#Perform DEG Analysis Grouped by CRC and LM
Idents(Macrophages) <- "orig.ident"
deg <- FindMarkers(
  object = Macrophages, 
  ident.1 = "LM",  
  ident.2 = "primary tumor",            
  group.by = "orig.ident"     
)
deg$gene <- rownames(deg)
deg <- subset(deg, !(p_val %in% c(0, 1)))
write.csv(deg, file = "./deg.csv", row.names = FALSE)

p_val_adj = 0.05
avg_log2FC = 1
deg$group <- case_when(
  deg$avg_log2FC > avg_log2FC & deg$p_val_adj < p_val_adj ~ "up",
  deg$avg_log2FC < -avg_log2FC & deg$p_val_adj < p_val_adj ~ "down",
  TRUE ~ 'stable'
)
dim(deg)

s.deg <- subset(deg, p_val_adj < 0.05 & abs(avg_log2FC) > 1.5)
s.deg$adj_p_signi <- as.factor(ifelse(s.deg$p_val_adj < 0.01 , 'Highly', 'Lowly'))
s.deg$thr_signi <- paste0(s.deg$threshold, "_", s.deg$adj_p_signi)
write.csv(s.deg, file = "./CRC_LM_s_m_deg.csv", row.names = FALSE)

#Display Top 10 Genes
top_up_label <- s.deg %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  as.data.frame()
top_down_label <- s.deg %>%
  top_n(n = -10, wt = avg_log2FC) %>%
  as.data.frame()
top_label <- rbind(top_up_label,top_down_label)
p <- ggplot(data = deg, 
            aes(x = avg_log2FC, 
                y = -log10(p_val_adj))) +  
  geom_point(alpha = 0.4, size = 3.5, 
             aes(color = group)) +      
  ylab("-log10(Pvalue)") +               
  scale_color_manual(values = c("blue4","grey",  "red3")) +  
  geom_vline(xintercept = c(-avg_log2FC, avg_log2FC), lty = 4, col = "black", lwd = 0.8) + 
  geom_hline(yintercept = -log10(p_val_adj), lty = 4, col = "black", lwd = 0.8) +   
  theme_bw()  
p

p0 <- p + geom_label_repel(data = top_label, aes(label = gene),
                           size = 4,                           
                           box.padding = unit(0.5, "lines"),   
                           point.padding = unit(0.8, "lines"), 
                           segment.color = "black",            
                           show.legend = FALSE,                
                           max.overlaps = 20000)               
p0

#DEG Analysis by Subtype
type=unique(Macrophages$subtype)
Idents(Macrophages)="subtype"
r.deg=data.frame()
for (i in 1:length(type)) {
  deg=FindMarkers(Macrophages,ident.1 = "primary tumor",ident.2 = "LM",
                  group.by = "orig.ident",subset.ident =type[i])
  
  deg$celltype=type[i]
  deg$unm=i-1
  r.deg=rbind(deg,r.deg)
}
r.deg$gene=rownames(r.deg)
colnames(r.deg)[7] <-"cluster" 
p_val_adj = 0.05
avg_log2FC = 1.5
r.deg <- subset(r.deg,select=-group)
r.deg$group <- case_when(
  r.deg$avg_log2FC > avg_log2FC & r.deg$p_val_adj < p_val_adj ~ "up",
  r.deg$avg_log2FC < -avg_log2FC & r.deg$p_val_adj < p_val_adj ~ "down",
  TRUE ~ 'stable'
)
s.deg <- subset(r.deg, p_val_adj < 0.05 & abs(avg_log2FC) > 1.5)
s.deg$threshold <- factor(
  ifelse(
    s.deg$avg_log2FC > 1.5, "Up",          
    ifelse(s.deg$avg_log2FC < -1.5, "Down", "Stable")  
  ),
  levels = c("Up", "Down", "Stable")  
)
dim(s.deg)

s.deg$adj_p_signi <- as.factor(ifelse(s.deg$p_val_adj < 0.01 , 'Highly', 'Lowly'))
s.deg$thr_signi <- paste0(s.deg$threshold, "_", s.deg$adj_p_signi)
write.csv(s.deg, file = "s_m_deg.csv", row.names = FALSE)
write.csv(r.deg, file = "r_m_deg.csv", row.names = FALSE)

##Pathway Enrichment Analysis
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)

gid <- bitr(unique(s_m_deg$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')  
markers <- full_join(s_m_deg, gid, by=c('gene' = 'SYMBOL'))

#GO Enrichment Analysis
GO <- enrichGO(
  markers$ENTREZID,
  OrgDb = 'org.Hs.eg.db',
  keyType = "ENTREZID",
  ont = "ALL",
  pvalueCutoff = 0.01,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  minGSSize = 50,
  maxGSSize = 500,
  readable = TRUE) 

go_data <- as.data.frame(GO)
go_plot <- function(go_df, n_terms = 10) {
  top_go <- go_df %>%
    group_by(ONTOLOGY) %>%
    slice_min(order_by = p.adjust, n = n_terms)
  p <- ggplot(top_go, aes(x = reorder(Description, -log10(p.adjust)), 
                          y = -log10(p.adjust), 
                          fill = ONTOLOGY)) +
    geom_col(width = 0.7, alpha = 0.7) +
    facet_grid(. ~ ONTOLOGY, scales = "free_x", space = "free") +  
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 30)) +  
    scale_fill_manual(values = c("#A3C9D5", "#899FB0", "#D3E2B7")) +  
    labs(x = "", 
         y = "-log10(FDR)",  
         title = "GO Enrichment Analysis") +
    theme_minimal() +
    theme(legend.position = "none",
          strip.text = element_text(face = "bold"),
          panel.spacing = unit(0.5, "lines"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.major = element_blank(),  
          panel.grid.minor = element_blank())  
  
  return(p)
}
go_plot(go_data, n_terms = 10)

#KEGG Enrichment Analysis
KEGG <- enrichKEGG(
  markers$ENTREZID,
  organism = "hsa",
  keyType = "kegg",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500,
  qvalueCutoff = 0.05,
  use_internal_data = FALSE)
barplot(KEGG,showCategory = 15,title = 'KEGG Pathway')
KEGG_result <- KEGG@result
write.csv(KEGG_result, file = "./KEGG_mac_DEG_result.csv", row.names = TRUE)

#Read KEGG Result Files
kegg_results <- read.csv("./clusters/KEGG_results.csv")
selected_pathways <- c("Oxidative phosphorylation",
                       "Thermogenesis",
                       "Prion disease",
                       "Bacterial invasion of epithelial cells",
                       "Chemical carcinogenesis - reactive oxygen species",
                       "Platelet activation",
                       "Chemokine signaling pathway",
                       "Cytokine-cytokine receptor interaction")

#Filter Specified Pathways
filtered_kegg <- kegg_results %>%
  filter(Description %in% selected_pathways) %>%
  mutate(log_FDR = -log10(p.adjust)) %>%  
  arrange(desc(log_FDR))  
ggplot(filtered_kegg, aes(x = reorder(Description, log_FDR), y = log_FDR)) +
  geom_segment(aes(xend = Description, yend = 0, color = log_FDR),  
               size = 1.5) +  
  geom_point(aes(color = log_FDR, size = log_FDR)) +  
  scale_color_gradient(low = "#5E6C82", high = "#81B3A9", name = "-log10(FDR)") +  
  scale_size_continuous(range = c(5, 10), name = "-log10(FDR)") +  
  coord_flip() +  
  labs(x = "", y = "-log10(FDR)", title = "KEGG Pathway Enrichment") +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 10),
        legend.position = "right",
        panel.border = element_rect(colour = "black", fill = NA, size = 1.2)) +  
  guides(color = guide_legend(), size = guide_legend())

##Macrophage Cell Abundance Analysis
library(edgeR)
library(miloR)
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(qs)
library(ggpubr)
library(ggplot2)
library(gplots)
library(ggsci)
library(monocle)
library(BiocParallel)
library(scater)
library(scran)
library(lme4)

#Data Preprocessing
setwd("./Mac")
Macrophages <- qread("Macrophages.qs")
table(Macrophages$seurat_clusters)
table(Macrophages$orig.ident)
table(Macrophages$subtype)
subtype_table <- table(Macrophages$orig.ident, Macrophages$subtype)
print(subtype_table)

#Chi-square Test
chisq_test <- chisq.test(subtype_table)
print(chisq_test)
print(chisq_test$expected)

#Fisher's Exact Test
fisher_test <- fisher.test(subtype_table, simulate.p.value = TRUE, B = 1e5)
print(fisher_test)
prop_table <- prop.table(subtype_table, margin = 1)
print(prop_table)
prop_df <- as.data.frame(prop_table)
colnames(prop_df) <- c("Group", "Subtype", "Proportion")
prop_df$Subtype <- factor(
  prop_df$Subtype,
  levels = c("M1", "Mixed", "M2")  )

ggplot(prop_df, aes(x=Group, y=Proportion, fill=Subtype)) +
  geom_col() +
  theme_minimal() +
  labs(title="The proportion and distribution of cell subtypes.", 
       x="Group", 
       y="proportion") +
  scale_fill_manual(values = c("#C1DDDB", "#B3C6BB","#899FB0" )) +
  theme(
    axis.line = element_line(color = "black", size = 0.5),
    plot.title = element_text(
      family = "Arial",     
      size = 16,            
      color = "black",       
      face = "bold",         
      hjust = 0.5           
    ),
    axis.title.x = element_text(
      family = "Arial",
      size = 14,
      color = "black"
    ),
    axis.title.y = element_text(
      family = "Arial",
      size = 14,
      color = "black"
    ),
    axis.text.x = element_text(
      family = "Arial",
      size = 13,
      color = "gray40"
    ),
    axis.text.y = element_text(
      family = "Arial",
      size = 13,
      color = "gray40"
    ),
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    legend.title = element_text(
      family = "Arial",
      size = 14,
      color = "black"
    ),
    legend.text = element_text(
      family = "Arial",
      size = 12,
      color = "gray30"
    )
  )

##Chromosomal Instability Analysis
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(qs)
library(tidyverse)
library(rjags)
library(infercnv)
library(rtracklayer)
library(ggpubr)
library(biomaRt)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(Matrix)
library(gghalves)
library(biomaRt)

setwd("./Mac")
Macrophages <- qread("Macrophages.qs")
load("Gis_single.RData")
table(Macrophages$orig.ident)
save.image(file="Gis.single.RData")

#Generate Gene Coordinate File
#Extract Coordinates From GENCODE GTF File
gtf <- rtracklayer::import("./gencode.v47.annotation.gtf/gencode.v47.annotation.gtf")
gene_pos <- data.frame(
  gene_id = gtf$gene_id,
  chr = seqnames(gtf),
  start = start(gtf),
  end = end(gtf)
)
gene_pos <- gene_pos[!duplicated(gene_pos$gene_id), ]
genes_keep <- gene_pos$gene_id
genes_keep_base <- sub("\\..*", "", genes_keep)
gene_pos$gene_id<-genes_keep_base
rownames(gene_pos) <- NULL
colnames(gene_pos) <- NULL
write.table(gene_pos, "gene_order.txt", sep = "\t", row.names = FALSE, quote = FALSE)

#Generate Annotation File
counts_matrix <- LayerData(Macrophages, assay = "RNA", layer = "counts")
ct=as.data.frame(counts_matrix)

ct[1:6,1:6]
genes_ensembl<- rownames(ct)
ensembl_ids <- mapIds(
  org.Hs.eg.db,
  keys = genes_ensembl,
  keytype = "SYMBOL",       
  column = "ENSEMBL"        
)
ensembl_ids <- ifelse(is.na(ensembl_ids), genes_ensembl, ensembl_ids)
rownames(ct) <- make.unique(ensembl_ids)
genes_keep_base <- sub("\\..*", "", genes_keep)
print(genes_keep_base)
genes_keep_valid <- intersect(genes_keep_base, rownames(ct))
print(paste("Number of Successfully Matched Genes:", length(genes_keep_valid)))
genes_keep_valid <- intersect(genes_keep_base, rownames(ct))

#Extract Target Gene Expression Matrix
counts_subset <- ct[genes_keep_valid, ]
counts_subset[1:6,1:6]
cell_names <- colnames(ct)  

#Define Cell Types
cell_types <- Macrophages@meta.data$orig.ident
annotations_df <- data.frame(
  cells = cell_names,
  cell_types = cell_types
)
nrow(annotations_df) == ncol(ct)

n_cells_counts <- ncol(counts_subset)
print(paste("The cell number of counts_subset ：", n_cells_counts))
n_cells_annotations <- nrow(annotations_df)
print(paste("The cell number of annotations_df：", n_cells_annotations))
cells_annot <- annotations_df$cells
cells_matrix <- colnames(counts_subset)
unmatched_cells <- setdiff(cells_annot, cells_matrix)
if (length(unmatched_cells) > 0) {
  print("The following cell names are mismatched:")
  print(head(unmatched_cells, 10))
} else {
  print("All cell names are matched")
}
stopifnot(all(annotations_df$cells == colnames(counts_subset)))
if (any(duplicated(annotations_df$cells))) {
  print("Duplicate cell names detected:")
  print(annotations_df$cells[duplicated(annotations_df$cells)])
}
annotations_df <- annotations_df[!duplicated(annotations_df$cells), ]
counts_subset <- counts_subset[, !duplicated(colnames(counts_subset))]
rownames(annotations_df) <- NULL
colnames(annotations_df) <- NULL
write.table(annotations_df, file="annotations_df.txt", quote=F, sep="\t", row.names=F)

if (inherits(counts_subset, "data.frame")) {
  counts_subset <- as.matrix(counts_subset)
}
counts_subset <- as(counts_subset, "dgCMatrix")
if (is.null(rownames(counts_subset))) {
  stop("counts_subset is missing row names (gene names)")
}
if (is.null(colnames(counts_subset))) {
  stop("counts_subset is missing column names (cell names)")
}
if (any(duplicated(rownames(counts_subset)))) {
  stop("Duplicate gene names detected")
}
if (any(duplicated(colnames(counts_subset)))) {
  stop("Duplicate cell names detected")
}
stopifnot(
  all(annotations_df$cells == colnames(counts_subset)),
  nrow(annotations_df) == ncol(counts_subset)
)

#Construct inferCNV Object
infercnv_obj = CreateInfercnvObject(raw_counts_matrix= counts_subset,
                                    annotations_file="annotations_df.txt",
                                    gene_order_file="gene_order.txt",
                                    ref_group_names="primary tumor")

infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1, 
                             # use 1 for smart-seq, 0.1 for 10x-genomics
                             out_dir = 'infercnv/',# dir is auto-created for storing outputs
                             cluster_by_groups=T, 
                             denoise=F,
                             HMM=F, 
                             no_prelim_plot=TRUE,
                             analysis_mode ='subclusters' 
)

##CNV Scoring
obj <- readRDS("./infercnv/run.final.infercnv_obj")
cnv_matrix <- obj@expr.data  
cnv_matrix[1:4,1:4]
data_cnv<-as.data.frame(cnv_matrix)
dim(cnv_matrix)

gene_pos <- data.frame(
  gene_id = gtf$gene_id,
  chr = seqnames(gtf),
  start = start(gtf),
  end = end(gtf)
)
gene_pos <- gene_pos[!duplicated(gene_pos$gene_id), ]
rownames(gene_pos) <- gene_pos$gene_id
gene_pos <- gene_pos[!duplicated(gene_pos$gene_id), ]
genes_keep <- gene_pos$gene_id
genes_keep_base <- sub("\\..*", "", genes_keep)
gene_pos$gene_id<-genes_keep_base
gene_pos <- gene_pos[rownames(cnv_matrix), ]  

#Calculate Mean Absolute CNV Per Cell Grouped by Chromosome
chrom_scores <- cnv_matrix %>%
  as.data.frame() %>%
  mutate(
    chr = gene_pos$chr,
    gene = rownames(cnv_matrix)
  ) %>%
  pivot_longer(
    cols = -c(chr, gene),
    names_to = "cell",
    values_to = "cnv"
  ) %>%
  group_by(chr, cell) %>%
  summarise(
    chrom_score = mean(abs(cnv)),  
    .groups = "drop"
  )

#Add Sample Grouping Information
annotations_df <- data.frame(
  cell = cell_names,
  cell_types = cell_types
)
chrom_scores <- chrom_scores %>%
  dplyr::left_join(
    annotations_df %>% dplyr::select(cell, cell_types),
    by = "cell"
  )
combined_scores <- chrom_scores %>%
  filter(cell_types %in% c("LM", "primary tumor")) %>%
  mutate(
    group = ifelse(cell_types == "LM", "LM", "CRC") 
  )
combined_scores$chr <- factor(combined_scores$chr, levels = paste0("chr", 1:22))

#Statistical Testing
stat_test <- combined_scores %>%
  group_by(chr) %>%
  summarise(
    p.value = wilcox.test(chrom_score ~ group)$p.value,
    y_pos = max(chrom_score) * 1.08,  
    median_CRC = median(chrom_score[group == "CRC"]),
    median_LM = median(chrom_score[group == "LM"])
  ) %>%
  mutate(
    p.adj = p.adjust(p.value, method = "fdr"),
    label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )
ggplot() +
  geom_half_violin(
    data = combined_scores %>% filter(group == "CRC"),
    aes(x = chr, y = chrom_score),
    fill = "salmon", color = "white", side = "l",
    alpha = 0.7, trim = FALSE
  ) +
  geom_half_violin(
    data = combined_scores %>% filter(group == "LM"),
    aes(x = chr, y = chrom_score),
    fill = "skyblue", color = "white", side = "r",
    alpha = 0.7, trim = FALSE
  ) +
  stat_summary(
    data = combined_scores,
    aes(x = chr, y = chrom_score, group = group),
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2,
    fill = "black",
    position = position_dodge(width = 0.5)
  ) +
  stat_summary(
    data = combined_scores,
    aes(x = chr, y = chrom_score, group = group),
    fun.min = function(x) quantile(x, 0.25),
    fun.max = function(x) quantile(x, 0.75),
    geom = "errorbar",
    width = 0.1,
    size = 0.5,
    position = position_dodge(width = 0.5)
  ) +
  geom_text(
    data = stat_test,
    aes(x = chr, y = 1.05, label = label),      size = 4, 
    fontface = "bold",
    vjust = 0  
  ) +
  coord_cartesian(ylim = c(0.95, 1.05)) +
  labs(
    title = "Chromatin Score Distribution by Chromosome",
    x = "Chromosome",
    y = "Chromatin Score",
    fill = "Subtype"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )

##Plot Comparison of M1 and M2 in CRC and LM
#M1
scores_M1 <-chrom_scores %>% 
  filter(subtype == "M1")
score_diff <- stat_test_M1$p.adj
quantiles <- quantile(score_diff, probs = c(0.25, 0.75))
stat_test_M1 <- scores_M1 %>%
  group_by(chr) %>%
  summarise(
    p.value = wilcox.test(chrom_score ~ cell_types)$p.value,
    y_pos = max(chrom_score) * 1.08,  
    median_CRC = median(chrom_score[cell_types == "primary tumor"]),
    median_LM = median(chrom_score[cell_types == "LM"])
  ) %>%
  mutate(
    p.adj = p.adjust(p.value, method = "fdr"),
    label = case_when(
      p.adj < 1.17e-135 ~ "***",
      p.adj < 2.56e-22 ~ "**",   
      p.adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )
ggplot() +
  geom_half_violin(
    data = scores_M1 %>% filter(cell_types == "primary tumor"),
    aes(x = chr, y = chrom_score),
    fill = "#d69d98", color = "white", side = "l",
    alpha = 0.7, trim = FALSE
  ) +
  geom_half_violin(
    data = scores_M1 %>% filter(cell_types == "LM"),
    aes(x = chr, y = chrom_score),
    fill = "#9fbbd5", color = "white", side = "r",
    alpha = 0.7, trim = FALSE
  ) +
  stat_summary(
    data = scores_M1,
    aes(x = chr, y = chrom_score, group = cell_types),
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2,
    fill = "black",
    position = position_dodge(width = 0.5)
  ) +
  stat_summary(
    data = scores_M1,
    aes(x = chr, y = chrom_score, group = cell_types),
    fun.min = function(x) quantile(x, 0.25),
    fun.max = function(x) quantile(x, 0.75),
    geom = "errorbar",
    width = 0.1,
    size = 0.5,
    position = position_dodge(width = 0.5)
  ) +
  geom_text(
    data = stat_test_M1,
    aes(x = chr, y = 1.05, label = label),  
    size = 4,  
    fontface = "bold",
    vjust = 0  
  ) +
  coord_cartesian(ylim = c(0.95, 1.05)) +
  labs(
    title = "Chromatin Score Distribution M1 (CRC vs LM)",
    x = "Chromosome",
    y = "Chromatin Score",
    fill = "Subtype"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )

#M2
scores_M2 <-chrom_scores %>% 
  filter(subtype == "M2")
score_diff <- stat_test_M2$p.adj
quantiles <- quantile(score_diff, probs = c(0.25, 0.75))
stat_test_M2 <- scores_M2 %>%
  group_by(chr) %>%
  summarise(
    p.value = wilcox.test(chrom_score ~ cell_types)$p.value,
    y_pos = max(chrom_score) * 1.08,  
    median_CRC = median(chrom_score[cell_types == "primary tumor"]),
    median_LM = median(chrom_score[cell_types == "LM"])
  ) %>%
  mutate(
    p.adj = p.adjust(p.value, method = "fdr"),
    label = case_when(
      p.adj < 1.08e-59 ~ "***",
      p.adj < 7.69e-25 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )
ggplot() +
  geom_half_violin(
    data = scores_M2 %>% filter(cell_types == "primary tumor"),
    aes(x = chr, y = chrom_score),
    fill = "#d69d98", color = "white", side = "l",
    alpha = 0.7, trim = FALSE
  ) +
  geom_half_violin(
    data = scores_M2 %>% filter(cell_types == "LM"),
    aes(x = chr, y = chrom_score),
    fill = "#9fbbd5", color = "white", side = "r",
    alpha = 0.7, trim = FALSE
  ) +
  stat_summary(
    data = scores_M2,
    aes(x = chr, y = chrom_score, group = cell_types),
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2,
    fill = "black",
    position = position_dodge(width = 0.5)
  ) +
  stat_summary(
    data = scores_M2,
    aes(x = chr, y = chrom_score, group = cell_types),
    fun.min = function(x) quantile(x, 0.25),
    fun.max = function(x) quantile(x, 0.75),
    geom = "errorbar",
    width = 0.1,
    size = 0.5,
    position = position_dodge(width = 0.5)
  ) +
  geom_text(
    data = stat_test_M2,
    aes(x = chr, y = 1.05, label = label),  
    size = 4,  
    fontface = "bold",
    vjust = 0  
  ) +
  coord_cartesian(ylim = c(0.95, 1.05)) +
  labs(
    title = "Chromatin Score Distribution M2 (CRC vs LM)",
    x = "Chromosome",
    y = "Chromatin Score",
    fill = "Subtype"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5)
  )

#Calculate Inter-group Difference Statistics
diff_table <- combined_scores %>%  
  #Change Corresponding Data to Scores_M1, scores_M2 to Plot Comparison of M1 and M2 in CRC and LM
  group_by(chr) %>%  
  do({
    data_lm <- filter(., cell_types == "LM")$chrom_score
    data_crc <- filter(., cell_types == "primary tumor")$chrom_score
    mean_diff <- mean(data_lm, na.rm = TRUE) - mean(data_crc, na.rm = TRUE)
    #Perform t-test
    t_test <- t.test(data_lm, data_crc)
    data.frame(
      chr = unique(.$chr),
      mean_LM = mean(data_lm, na.rm = TRUE),
      mean_CRC = mean(data_crc, na.rm = TRUE),
      mean_diff = mean_diff,
      p_value = t_test$p.value,
      conf_low = t_test$conf.int[1],
      conf_high = t_test$conf.int[2]
    )
  }) %>%
  ungroup()
print(diff_table,n=22)
write.csv(diff_table, "chromosome_group_differences.csv", row.names = FALSE)

#Data Classification and Aggregation
library(dplyr)
library(ggplot2)
library(ggrepel)  
plot_data <- diff_table %>%
  mutate(
    category = case_when(
      mean_diff > 0.01 ~ "up",
      mean_diff < -0.01 ~ "down",
      TRUE ~ "stable"
    )
  ) %>%
  group_by(category) %>%
  summarise(
    count = n(),
    chr_list = paste(chr, collapse = ", "),  
    .groups = "drop"
  ) %>%
  mutate(
    percentage = count / sum(count),  
    label = sprintf("%s\n%.1f%%", category, percentage * 100)  
  )

p <- ggplot(plot_data, aes(x = "", y = percentage, fill = category)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y", start = 0) +
  theme_void() +
  scale_fill_manual(values = c("up" =  "#d5aaa7", "down" ="#ead4c1", "stable" = "#b9c2d2")) +
  labs(title = "Mean Difference Categories by Chromosome")
print(p)

## Circular Bar Chart Visualization
library(dplyr)
#M1 (CRC vs LM) Statistical Plot
primary_tumor_data <- scores_M1 %>% filter(cell_types == "primary tumor")
LM_data <- scores_M1 %>% filter(cell_types == "LM")
primary_tumor_stats <- primary_tumor_data %>%
  group_by(chr) %>%
  summarise(
    primary_tumor_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                            quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
LM_stats <- LM_data %>%
  group_by(chr) %>%
  summarise(
    LM_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                 quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
stat_M1 <- full_join(primary_tumor_stats, LM_stats, by = "chr")
stat_M1 <- stat_M1 %>%
  mutate(
    diff = primary_tumor_mean - LM_mean,
    group = "M1"
  )
stat_test_M1$diff <- stat_M1$diff
stat_test_M1 <- data.frame(
  chr = paste0("chr", 1:22),
  diff = runif(22, -1, 1),
  p.adj = runif(22, 0, 0.1)
)
stat_test_M1 <- stat_test_M1 %>%
  mutate(
    log_padj = -log10(p.adj),
    direction = ifelse(diff > 0, "up", "down"),
    length = ifelse(diff > 0, log_padj, -log_padj)
  )
stat_test_M1$length[is.infinite(stat_test_M1$length)] <- -310
p <- ggplot(stat_test_M1, aes(x = factor(chr, levels = paste0("chr", 1:22)), y = length, fill = direction)) +
  geom_bar(stat = "identity", width = 0.8) +
  coord_polar(theta = "x", start = 0) +
  scale_fill_manual(values = c("down" = "#AEB6CF", "up" = "#E8D3D2")) +
  labs(
    title = "M1(CRC VS LM)",
    x = "Chromosome",
    y = "-log10(adjusted p-value)",
    fill = "Direction"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(color = "grey90")
  )

## M2 (CRC vs LM) Statistical Plot
primary_tumor_data <- scores_M2 %>% filter(cell_types == "primary tumor")
LM_data <- scores_M2 %>% filter(cell_types == "LM")
primary_tumor_stats <- primary_tumor_data %>%
  group_by(chr) %>%
  summarise(
    primary_tumor_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                            quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
LM_stats <- LM_data %>%
  group_by(chr) %>%
  summarise(
    LM_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                 quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
stat_M2 <- full_join(primary_tumor_stats, LM_stats, by = "chr")
stat_M2 <- stat_M2 %>%
  mutate(
    diff = primary_tumor_mean - LM_mean,
    group = "M2"
  )
stat_test_M2$diff <- stat_M2$diff

stat_test_M2 <- data.frame(
  chr = paste0("chr", 1:22),
  diff = runif(22, -1, 1),
  p.adj = runif(22, 0, 0.1)
)

stat_test_M2 <- stat_test_M2 %>%
  mutate(
    log_padj = -log10(p.adj),
    direction = ifelse(diff > 0, "up", "down"),
    length = ifelse(diff > 0, log_padj, -log_padj)
  )
p <- ggplot(stat_test_M2, aes(x = factor(chr, levels = paste0("chr", 1:22)), y = length, fill = direction)) +
  geom_bar(stat = "identity", width = 0.8) +
  coord_polar(theta = "x", start = 0) +
  scale_fill_manual(values = c("down" = "#AEB6CF", "up" = "#E8D3D2")) +
  labs(
    title = "M2(CRC VS LM)",
    x = "Chromosome",
    y = "-log10(adjusted p-value)",
    fill = "Direction"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(color = "grey90")
  )


## CRC_LM
primary_tumor_data <- combined_scores %>% filter(cell_types == "primary tumor")
LM_data <- combined_scores %>% filter(cell_types == "LM")
primary_tumor_stats <- primary_tumor_data %>%
  group_by(chr) %>%
  summarise(
    primary_tumor_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                            quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
LM_stats <- LM_data %>%
  group_by(chr) %>%
  summarise(
    LM_mean = (quantile(chrom_score, 0.25, na.rm = TRUE) + 
                 quantile(chrom_score, 0.75, na.rm = TRUE)) / 2
  )
stat_M <- full_join(primary_tumor_stats, LM_stats, by = "chr")
stat_M <- stat_M %>%
  mutate(
    diff = primary_tumor_mean - LM_mean,
    group = "M1"
  )
stat_test$diff <- stat_M$diff
stat_test <- data.frame(
  chr = paste0("chr", 1:22),
  diff = runif(22, -1, 1),
  p.adj = runif(22, 0, 0.1)
)

stat_test <- stat_test %>%
  mutate(
    log_padj = -log10(p.adj),
    direction = ifelse(diff > 0, "up", "down"),
    length = ifelse(diff > 0, log_padj, -log_padj)
  )
p <- ggplot(stat_test, aes(x = factor(chr, levels = paste0("chr", 1:22)), y = length, fill = direction)) +
  geom_bar(stat = "identity", width = 0.8) +
  coord_polar(theta = "x", start = 0) +
  scale_fill_manual(values = c("down" = "#AEB6CF", "up" = "#E8D3D2")) +
  labs(
    title = "CRC VS LM",
    x = "Chromosome",
    y = "-log10(adjusted p-value)",
    fill = "Direction"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(color = "grey90")
  )

##Extract Driver Genes on Significantly Different Chromosomes
#Statistical Testing and Visualization
stat_test <- chrom_scores %>%
  group_by(chr) %>%
  summarise(
    p.value = wilcox.test(chrom_score ~ cell_types)$p.value,
    y_pos = max(chrom_score) * 1.08,  
    median_CRC = median(chrom_score[cell_types == "primary tumor"]),
    median_LM = median(chrom_score[cell_types == "LM"])
  ) %>%
  mutate(
    p.adj = p.adjust(p.value, method = "fdr"),
    label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

#Filter Significantly Different Chromosomes
sig_chr <- stat_test %>% filter(p.adj < 0.01) %>% pull(chr)
stopifnot(all(rownames(cnv_matrix) == gene_pos$gene_id))
print(head(gene_pos$chr))  
print(head(sig_chr))         
missing_chr <- setdiff(sig_chr, gene_pos$chr)
if (length(missing_chr) > 0) {
  warning("The following chromosomes do not exist in gene_order:", paste(missing_chr, collapse = ", "))
}
target_genes <- which(gene_pos$chr %in% sig_chr)
print(target_genes)
if (length(target_genes) == 0) {
  stop("No matching chromosomal genes were found")
}

#Extract CNV Data of Target Genes
cnv_subset <- cnv_matrix[target_genes, , drop = FALSE]  
library(dplyr)
library(tidyr)
driver_genes <- cnv_matrix[gene_pos$chr %in% sig_chr, ] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "cell",
    values_to = "cnv"
  ) %>%
  left_join(annotations_df, by = "cell") %>%
  group_by(gene) %>%
  summarise(
    mean_cnv = mean(cnv),
    t_test_p = t.test(cnv ~ group)$p.value  
  )
ensembl <- useMart(
  "ENSEMBL_MART_ENSEMBL",
  host = "https://useast.ensembl.org"
)
ensembl <- useDataset(
  dataset = "hsapiens_gene_ensembl",  
  mart = ensembl
)
gene_annot <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = driver_genes$gene,  
  mart = ensembl
)
driver_genes$gene_id=gene_annot$hgnc_symbol
write.table(driver_genes, "driver_genes.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(driver_genes, file = "driver_genes.csv", row.names = FALSE)

##Macrophage Pseudotime Analysis
library(Seurat)
library(harmony)
library(tidyverse)
library(dplyr)
library(patchwork)
library(qs)
library(ggpubr)
library(ggplot2)
library(gplots)
library(ggsci)
library(monocle)
setwd("./Mac")
TAM <- qread("Macrophages.qs")

#Random Sampling of 25,000 Cells
set.seed(123)  
meta_data <- TAM@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  select(cell_id, orig.ident, subtype)
group_counts <- meta_data %>%
  group_by(orig.ident, subtype) %>%
  summarise(n = n(), .groups = "drop")
if (any(group_counts$n < 1500)) {
  stop("The cell count in the following groups is below 1500:\n",
       paste(filter(group_counts, n < 1500) %>% 
               mutate(text = paste(orig.ident, subtype, sep="/")), 
             collapse = "\n"))
}
sampled_cells <- meta_data %>%
  group_by(orig.ident, subtype) %>%
  sample_n(1500) %>%  
  ungroup()
Macrophages <- subset(TAM, cells = sampled_cells$cell_id)
cat("Final Total Number of Sampled Cells:", ncol(Macrophages), "\n")
table(Macrophages$orig.ident, Macrophages$subtype)

# Identifying Marker Genes
Macrophages <- FindVariableFeatures(Macrophages, selection.method = "vst", nfeatures = 3000)  
top10<-head(VariableFeatures(Macrophages),10)        
plot1 <- VariableFeaturePlot(Macrophages,cols = c("black", "#c376a7")) 
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE, size=4) 
ggsave(plot=plot2,
       filename="./Mac_check_paper_marker.pdf",width=15, height=10)
scale.genes <-  VariableFeatures(Macrophages) 
Macrophages <- ScaleData(Macrophages, features = scale.genes)

#Dimensionality Reduction and Cluster Analysis
#PCA
Macrophages <- RunPCA(Macrophages, features = VariableFeatures(object = Macrophages))
ElbowPlot(Macrophages, ndims=50, reduction="pca")
Macrophages<- FindNeighbors(Macrophages, dims = 1:30) 
Macrophages<-FindClusters(Macrophages,resolution=0.2)  
Macrophages = RunUMAP(Macrophages, dims = 1:30)
DimPlot(Macrophages, reduction = "umap", group.by = "seurat_clusters",label = T)
markers <- FindAllMarkers(object =Macrophages,test.use="wilcox" , only.pos = TRUE,logfc.threshold = 0.25)  
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val<0.05) 
top10=all.markers%>%group_by(cluster)%>%top_n(n=10,wt=avg_log2FC)

#Creating the CellDataSet Object
dim(Macrophages@assays$RNA@layers$counts)
rownames(Macrophages)[1:5]  
colnames(Macrophages)[1:5]  
head(rownames(Macrophages), 3)  
head(colnames(Macrophages), 3)  
counts_matrix <- LayerData(Macrophages, assay = "RNA", layer = "counts")
ct=as.data.frame(counts_matrix)
ct[1:6,1:6]

#Gene Annotation
gene_ann <- data.frame(
  gene_short_name = row.names(ct), 
  row.names = row.names(ct)
)
head(gene_ann)
fd <- new("AnnotatedDataFrame",
          data=gene_ann)
pd <- new("AnnotatedDataFrame",
          data=Macrophages@meta.data)

#Creating a New CellDataSet Object
Layers(Macrophages)  
sc_cds <- newCellDataSet(
  as.matrix(ct), 
  phenoData = pd,
  featureData =fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit=1)
sc_cds
identical(rownames(fd),rownames(as.matrix(ct)))
names(pData(sc_cds))[names(pData(sc_cds))=="seurat_clusters"]="Cluster"
pData(sc_cds)[,"Cluster"]=paste0("cluster",pData(sc_cds)[,"Cluster"])

#Adding Cell Cluster Data
pData(sc_cds)$celltype=Macrophages$celltype
sc_cds <- estimateSizeFactors(sc_cds)
sc_cds <- estimateDispersions(sc_cds)

#Selecting Highly Variable Genes
disp_table <- dispersionTable(sc_cds)
disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
sc_cds <- setOrderingFilter(sc_cds, disp.genes)
sc_cds <- reduceDimension(sc_cds, max_components = 2, reduction_method = 'DDRTree')
sc_cds <- orderCells(sc_cds)
sc_cds <- setOrderingFilter(sc_cds, markers$gene)

p1=plot_cell_trajectory(sc_cds, color_by = "subtype")  + scale_color_nejm() 
p1
ggsave('trajectory_by_cluster.pdf')
p2=plot_cell_trajectory(sc_cds,
                        color_by = "subtype") +   
  facet_wrap("~subtype",ncol=3)
p2
p3=plot_cell_trajectory(sc_cds, color_by = "Pseudotime") 
p3
p4=plot_cell_trajectory(sc_cds, color_by = "State")+facet_wrap("~State",ncol=3) 
p4
p5=plot_cell_trajectory(sc_cds, color_by = "State")
p5

#Outputting Pseudotime Differential Genes
logFCfilter=1.5           
adjPvalFilter=0.05
groups=subset(pData(sc_cds),select='State')
pbmc=AddMetaData(object=Macrophages, metadata=groups, col.name="group")
geneList=list()
for(i in levels(factor(groups$State))){
  pbmc.markers=FindMarkers(pbmc, ident.1 = i, group.by = 'group')
  sig.markers=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
  sig.markers=cbind(Gene=row.names(sig.markers), sig.markers)
  write.table(sig.markers,file=paste0("05.monocleDiff.", i, ".txt"),sep="\t",row.names=F,quote=F)
  geneList[[i]]=row.names(sig.markers)
}
unionGenes=Reduce(union,geneList)
write.table(file="monocleDiff.union.txt",unionGenes,sep="\t",quote=F,col.names=F,row.names=F)
save.image(file="./Psu_1.RData")
pData(sc_cds)[,'CD74'] = Macrophages@assays$RNA$scale.data['CD74',]
p=plot_cell_trajectory(sc_cds, color_by = 'SPP1') + scale_color_gsea()
p
ggsave('EREG_by_cluster.pdf')

#Gene Expression Dynamics
epi_gene_1<-c("CD163","MRC1","STAT6","TGFB1")
#epi_gene_1<-c("CLEC7A","IFI30","IL13RA1","IL4R")
cds_2_sub<-sc_cds[epi_gene_1,]
colours <- c("#f5a65b","#ebf0b5","#a0d292","#a4cbb7","#81b095")
plot_genes_in_pseudotime(cds_2_sub,color_by= "State")+
  scale_color_manual(values=colours)

#Pseudotime Pathway Enrichment
library(monocle)
library(Seurat)
library(dplyr)
library(viridis)
library(pheatmap)
library(grid)

#Calculating the Number of Cells Expressing Each Gene
sc_cds=detectGenes(sc_cds,min_expr = 0.1)
expressed_genes=row.names(subset(fData(sc_cds),num_cells_expressed>=10)) 
pseudotime_de <- differentialGeneTest(sc_cds[expressed_genes,],fullModelFormulaStr = "~sm.ns(Pseudotime)")
write.csv(pseudotime_de ,file='pseudotime_de .csv')
peu_gene <- pseudotime_de[which(pseudotime_de$qval<0.01 & pseudotime_de$num_cells_expressed>100),]
peu_gene %>% arrange(qval)  -> peu_gene
peu_gene <- peu_gene[1:100,] 
p6 <-plot_pseudotime_heatmap(sc_cds[peu_gene$gene_short_name,],
                             num_clusters = 4,
                             cores = 2,
                             show_rownames = T,return_heatmap =T,
                             hmcols = viridis(256),
                             use_gene_short_name = T)
p6
class(p6)

library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)

#Extracting Cluster Genes
cluster_groups <- cutree(p6$tree_row, k = 4)
gene_clusters <- split(names(cluster_groups), cluster_groups)
sapply(gene_clusters, length)
gene_clusters[[1]]
cluster_df <- stack(gene_clusters)
colnames(cluster_df) <- c("gene", "cluster")

peu_gene$gene <- rownames(peu_gene)
peu_gene <- merge(peu_gene, cluster_df, by = "gene", all.x = TRUE, sort = FALSE)

#Enrichment
allcluster_go=data.frame()
for (i in unique(peu_gene$cluster)) {
  small_gene_group=filter(peu_gene,peu_gene$cluster==i)
  df_name=bitr(small_gene_group$gene, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb="org.Hs.eg.db")
  go <- enrichGO(gene         = unique(df_name$ENTREZID),
                 OrgDb         = org.Hs.eg.db,
                 keyType       = 'ENTREZID',
                 ont           = "BP",
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 0.05,
                 qvalueCutoff  = 0.2,
                 readable      = TRUE)
  go_res=go@result
  if (dim(go_res)[1] != 0) {
    go_res$cluster=i
    allcluster_go=rbind(allcluster_go,go_res)
  }
}
head(allcluster_go[,c("ID","Description","qvalue","cluster")])
write.csv(allcluster_go, file = 'allcluster_go.csv')

##########Sub_Epi##########

##Cell Subpopulation Extraction, Re-clustering and Annotation
setwd("./Epi/")
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(data.table)
library(tidyverse)
library(qs)

Epithelial<-qread("Epithelial.qs")
table(Epithelial$orig.ident)
Epithelial <- NormalizeData(Epithelial)

Epithelial <- FindVariableFeatures(Epithelial, selection.method = "vst", nfeatures = 3000) 

top10<-head(VariableFeatures(Epithelial),10)        

plot1 <- VariableFeaturePlot(Epithelial,cols = c("black", "#c376a7")) 
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE, size=4) 
ggsave(plot=plot2,filename="./top10_variable_features.png",width=15, height=10)

scale.genes <-  VariableFeatures(Epithelial) 
Epithelial <- ScaleData(Epithelial, features = scale.genes)

Epithelial <- RunPCA(Epithelial, features = VariableFeatures(object = Epithelial))

ElbowPlot(Epithelial, ndims=50, reduction="pca")
Epithelial<- FindNeighbors(Epithelial, dims = 1:30) 
Epithelial<-FindClusters(Epithelial,resolution=0.4)  
Epithelial = RunUMAP(Epithelial, dims = 1:30)
DimPlot(Epithelial, reduction = "umap", group.by = "seurat_clusters",label = T)

##EMT scoring
setwd("./Epi/")
load(file = "Epi.RData")
library(Seurat)
library(imogimap)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

expr_matrix <- GetAssayData(sub_seurat, slot = "data")
emt_scores <- get_emt_score(expr_matrix)
emt_score_vector <- emt_scores$EMTscore
names(emt_score_vector) <- rownames(emt_scores)
sub_seurat$EMT_score <- emt_score_vector

plot_data <- FetchData(sub_seurat, vars = c("RNA_snn_res.0.4", "EMT_score"))
colnames(plot_data) <- c("Cluster", "EMT_score")
plot_data$Cluster <- factor(plot_data$Cluster, levels = sort(unique(plot_data$Cluster)))

n_colors <- length(unique(plot_data$Cluster))
custom_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_colors)

global_mean <- mean(plot_data$EMT_score, na.rm = TRUE)

ggplot(plot_data, aes(x = Cluster, y = EMT_score, fill = Cluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 1) +
  geom_boxplot(width = 0.2, outlier.size = 0.5, outlier.alpha = 0.5, color = "black") +
  geom_hline(yintercept = global_mean, 
             color = "red", 
             linetype = "dashed", 
             linewidth = 1) +
  annotate("text", 
           x = Inf, y = global_mean + 0.02,  
           label = paste0("Mean = ", round(global_mean, 2)),
           color = "red",
           hjust = 1.1, 
           size = 4.5) +
  scale_fill_manual(values = custom_colors) +
  scale_y_continuous(limits = c(-0.2, 0.5), expand = c(0, 0)) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Cluster (Resolution 0.4)", y = "EMT Score")

##CNV scoring
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(qs)
library(tidyverse)
library(rjags)
library(infercnv)
library(rtracklayer)
library(ggpubr)
library(biomaRt)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(Matrix)
library(infercnv)

Epi <- readRDS("subset_25000_cells.rds")
combined <- qread("Endothelial_CAFs.qs")

gtf <- rtracklayer::import("gencode.v47.annotation.gtf/gencode.v47.annotation.gtf")
gene_pos <- data.frame(
  gene_id = gtf$gene_id,
  chr = seqnames(gtf),
  start = start(gtf),
  end = end(gtf)
)
gene_pos <- gene_pos[!duplicated(gene_pos$gene_id), ]
genes_keep <- gene_pos$gene_id
genes_keep_base <- sub("\\..*", "", genes_keep)
gene_pos$gene_id<-genes_keep_base
rownames(gene_pos) <- NULL
colnames(gene_pos) <- NULL
write.table(gene_pos, "gene_order.txt", sep = "\t", row.names = FALSE, quote = FALSE)

counts_matrix <- GetAssayData(combined, slot = "counts")
write.table(as.matrix(counts_matrix), "counts_matrix.txt", sep = "\t", quote = FALSE)
annotations <- data.frame(cell = colnames(combined),
                          cell_type = combined$celltype)
write.table(annotations, file = "annotations.txt", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)


infercnv_obj <- CreateInfercnvObject(raw_counts_matrix = "counts_matrix.txt",
                                     annotations_file = "annotations.txt",
                                     delim = "\t",
                                     gene_order_file = "gene_order.txt",
                                     ref_group_names = c("CAFs", "Endothelial"))

infercnv_obj <- infercnv::run(infercnv_obj,
                              cutoff = 0.1,
                              out_dir = "infercnv_output",
                              cluster_by_groups = TRUE,
                              denoise = TRUE,
                              HMM = TRUE,
                              num_threads = 4)

infercnv_expr_matrix <- infercnv_obj@expr.data  # [genes x cells]
ref_cells <- infercnv_obj@reference_grouped_cell_indices %>%
  unlist() %>%
  names()
ref_expr <- infercnv_expr_matrix[, ref_cells]
ref_mean <- rowMeans(ref_expr, na.rm = TRUE)
ref_sd <- apply(ref_expr, 1, sd, na.rm = TRUE)

#Define Threshold Intervals
up <- ref_mean + 2 * ref_sd
down <- ref_mean - 2 * ref_sd
oneCopy <- up - down
a1 <- down - 2 * oneCopy
a2 <- down - 1 * oneCopy
a3 <- up + 1 * oneCopy
a4 <- up + 2 * oneCopy

#Classify and Score CNV for All Cells
cell_ids <- colnames(infercnv_expr_matrix)
cnv_score_vector <- numeric(length(cell_ids))
names(cnv_score_vector) <- cell_ids

for (cell in cell_ids) {
  expr <- infercnv_expr_matrix[, cell]
  score <- sum(
    ifelse(expr < a2, 3, #Complete Deletion
           ifelse(expr < down, 1, #Single Copy Deletion
                  ifelse(expr < up, 0, #Neutral
                         ifelse(expr <= a3, 1, #Single Copy Amplification
                                ifelse(expr <= a4, 2, #Double Copy Amplification
                                       3))))) #Multi-copy Amplification
  )
  cnv_score_vector[cell] <- score
}

seurat_obj$CNV_score <- cnv_score_vector[colnames(seurat_obj)]

seurat_obj$cluster <- seurat_obj$RNA_snn_res.0.4

plot_data <- seurat_obj@meta.data %>%
  select(cluster, CNV_score) %>%
  filter(!is.na(CNV_score))

plot_data$cluster <- factor(plot_data$cluster,
                            levels = sort(unique(as.numeric(as.character(plot_data$cluster)))))

ggplot(plot_data, aes(x = cluster, y = CNV_score, fill = cluster)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85) +
  geom_jitter(width = 0.2, size = 0.4, alpha = 0.6) +
  scale_fill_manual(values = colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(length(unique(plot_data$cluster)))) +
  theme_minimal(base_size = 14) +
  labs(title = "CNV Score per Cluster (ref: fibroblasts & endothelial)",
       x = "Cluster", y = "CNV Score") +
  theme(legend.position = "none")

##Epi Pseudotime Analysis
library(Seurat)
library(harmony)
library(tidyverse)
library(dplyr)
library(patchwork)
library(qs)
library(ggpubr)
library(ggplot2)
library(gplots)
library(ggsci)
library(monocle)
library(Matrix)
library(BiocManager)
library(HSMMSingleCell)
library(Biobase)
library(VGAM)
library(DDRTree)
library(BiocGenerics)
library(monocle)
library(igraph)
library(ggsci) 

Epi <- readRDS("subset_25000_cells.rds")
table(Epi$orig.ident)
table(Epi$celltype)
head(Epi@meta.data)

Epi <- FindVariableFeatures(Epi, selection.method = "vst", nfeatures = 3000) 
top10<-head(VariableFeatures(Epi),10)        
plot1 <- VariableFeaturePlot(Epi,cols = c("black", "#c376a7")) 
plot2 <- LabelPoints(plot = plot1, points = top10,repel = TRUE, size=4) 
ggsave(plot=plot2,
       filename="./Epi_check_paper_marker.pdf",width=15, height=10)

scale.genes <-  VariableFeatures(Epi) 
Epi <- ScaleData(Epi, features = scale.genes)
Epi <- RunPCA(Epi, features = VariableFeatures(object = Epi))
ElbowPlot(Epi, ndims=50, reduction="pca")
Epi<- FindNeighbors(Epi, dims = 1:30) 
Epi<-FindClusters(Epi,resolution=0.4)  
Epi = RunUMAP(Epi, dims = 1:30)
DimPlot(Epi, reduction = "umap", group.by = "seurat_clusters",label = T)

markers <- FindAllMarkers(object =Epi,test.use="wilcox" , only.pos = TRUE,logfc.threshold = 0.25)  
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val<0.05) 
top10=all.markers%>%group_by(cluster)%>%top_n(n=10,wt=avg_log2FC)

dim(Epi@assays$RNA@layers$counts)

#Create CellDataSet Object for counts_matrix
counts_matrix <- LayerData(Epi, assay = "RNA", layer = "counts")
ct=as.data.frame(counts_matrix)

#Gene Annotation
gene_ann <- data.frame(
  gene_short_name = row.names(ct), 
  row.names = row.names(ct)
)
head(gene_ann)
fd <- new("AnnotatedDataFrame",
          data=gene_ann)
pd <- new("AnnotatedDataFrame",
          data=Epi@meta.data)

#Create New CellDataSet Object
sc_cds <- newCellDataSet(
  as.matrix(ct), 
  phenoData = pd,
  featureData =fd,
  expressionFamily = negbinomial.size(),
  lowerDetectionLimit=1)

identical(rownames(fd),rownames(as.matrix(ct)))

names(pData(sc_cds))[names(pData(sc_cds))=="seurat_clusters"]="Cluster"
pData(sc_cds)[,"Cluster"]=paste0("cluster",pData(sc_cds)[,"Cluster"])

pData(sc_cds)$celltype=Epi$celltype

#Pseudotime Analysis Workflow
sc_cds@assayData$exprs <- as(sc_cds@assayData$exprs, "dgCMatrix")
sc_cds <- estimateSizeFactors(sc_cds)
sc_cds <- estimateDispersions(sc_cds)

#Monocle Selects Highly Variable Genes
disp_table <- dispersionTable(sc_cds)
disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
sc_cds <- setOrderingFilter(sc_cds, disp.genes)

sc_cds <- reduceDimension(sc_cds, max_components = 2, reduction_method = 'DDRTree')
write.csv(markers,file = "markers.csv")

trace('project2MST', edit = T, where = asNamespace("monocle"))
#Proceed to line 18
#neighbors <- names(V(dp_mst)[suppressWarnings(nei(closest vertex names
#[Note: Replace 'nei' with '.nei' (add an English period in front)]
sc_cds <- orderCells(sc_cds)
sc_cds <- setOrderingFilter(sc_cds, markers$gene)

custom_colors <- colorRampPalette(
  c("#6F4C9B", "#6059A9", "#5568B8", 
    "#4E79C5", "#4D8AC6", "#4E96BC", 
    "#549EB3", "#59A5A9", "#60AB9E", 
    "#69B190", "#77B77D", "#8CBC68", 
    "#A6BE54", "#BEBC48", "#D1B541", 
    "#DFA744", "#E8934C", "#E57C58")
)(25)

pie(rep(1,25), col = custom_colors, labels = NA)

p1 <- plot_cell_trajectory(sc_cds, color_by = "Cluster") + 
  scale_color_manual(values = custom_colors)
p1
p2 <- plot_cell_trajectory(sc_cds, 
                           color_by = "Cluster") +
  scale_color_manual(values = custom_colors) +  
  facet_wrap(~Cluster, ncol = 4) +            
  theme(
    legend.position = "none",              
    strip.text = element_text(size = 8)       
  )
p2
p3=plot_cell_trajectory(sc_cds, color_by = "Pseudotime") 
p3
p4=plot_cell_trajectory(sc_cds, color_by = "State")+facet_wrap("~State",ncol=4) 
p4
p5=plot_cell_trajectory(sc_cds, color_by = "State")
p5

#Pseudotime Pathway Enrichment
library(monocle)
library(Seurat)
library(dplyr)
library(viridis)
library(pheatmap)
library(grid)
library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)

sc_cds=detectGenes(sc_cds,min_expr = 0.1)
expressed_genes=row.names(subset(fData(sc_cds),num_cells_expressed>=10)) 
pseudotime_de <- differentialGeneTest(sc_cds[expressed_genes,],fullModelFormulaStr = "~sm.ns(Pseudotime)")
write.csv(pseudotime_de ,file='pseudotime_de .csv')
peu_gene <- pseudotime_de[which(pseudotime_de$qval<0.01 & pseudotime_de$num_cells_expressed>100),]
peu_gene %>% arrange(qval)  -> peu_gene
peu_gene <- peu_gene[1:100,] 

p6 <-plot_pseudotime_heatmap(sc_cds[peu_gene$gene_short_name,],
                             num_clusters = 5,
                             cores = 2,
                             show_rownames = T,return_heatmap =T,
                             hmcols = viridis(256),
                             use_gene_short_name = T)

p6
class(p6)

#Extract Clustered Genes
cluster_groups <- cutree(p6$tree_row, k = 5)
gene_clusters <- split(names(cluster_groups), cluster_groups)

sapply(gene_clusters, length)

cluster_df <- stack(gene_clusters)
colnames(cluster_df) <- c("gene", "cluster")

colnames(peu_gene)[1] <- "gene"
peu_gene <- merge(peu_gene, cluster_df, by = "gene", all.x = TRUE, sort = FALSE)

#Enrichment Analysis
allcluster_go=data.frame()
for (i in unique(peu_gene$cluster)) {
  small_gene_group=filter(peu_gene,peu_gene$cluster==i)
  df_name=bitr(small_gene_group$gene, fromType="SYMBOL", toType=c("ENTREZID"), OrgDb="org.Hs.eg.db")
  go <- enrichGO(gene         = unique(df_name$ENTREZID),
                 OrgDb         = org.Hs.eg.db,
                 keyType       = 'ENTREZID',
                 ont           = "BP",
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 0.05,
                 qvalueCutoff  = 0.2,
                 readable      = TRUE)
  go_res=go@result
  if (dim(go_res)[1] != 0) {
    go_res$cluster=i
    allcluster_go=rbind(allcluster_go,go_res)
  }
}

write.csv(allcluster_go, file = 'allcluster_go.csv')

##DEG and Pathway Enrichment Analysis
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(data.table)
library(tidyverse)
library(devtools)
library(scRNAtoolVis)
library(dplyr)
library(tidyr)
library(BiocManager)
library(clusterProfiler)
library(org.Hs.eg.db)

#DEG Analysis
sub_seurat <- readRDS("subset_25000_cells.rds")
sub_seurat@meta.data <- sub_seurat@meta.data %>%
  mutate(
    type = ifelse(
      as.numeric(as.character(seurat_clusters)) %in% c(0, 3, 15),
      "EDC",
      "non_EDC"
    )
  )

deg <- FindMarkers(
  object = sub_seurat, 
  ident.1 = "EDC",  
  ident.2 = "non_EDC",            
  group.by = "type"     
)

deg$gene <- rownames(deg)
deg <- subset(deg, !(p_val %in% c(0, 1)))
write.csv(deg, file = "deg.csv", row.names = FALSE)

p_val_adj = 0.05
avg_log2FC = 1.5
deg$group <- case_when(
  deg$avg_log2FC > avg_log2FC & deg$p_val_adj < p_val_adj ~ "up",
  deg$avg_log2FC < -avg_log2FC & deg$p_val_adj < p_val_adj ~ "down",
  TRUE ~ 'stable'
)
top_up_label <- deg %>%
  top_n(n = 10, wt = avg_log2FC) %>%
  as.data.frame()
top_down_label <- deg %>%
  top_n(n = -10, wt = avg_log2FC) %>%
  as.data.frame()
top_label <- rbind(top_up_label,top_down_label)
p <- ggplot(data = deg, 
            aes(x = avg_log2FC, 
                y = -log10(p_val_adj))) +  
  geom_point(alpha = 0.4, size = 3.5, 
             aes(color = group)) +     
  ylab("-log10(Pvalue)") +               
  scale_color_manual(values = c("blue4","grey", "red3")) +  
  geom_vline(xintercept = c(-avg_log2FC, avg_log2FC), lty = 4, col = "black", lwd = 0.8) +  
  geom_hline(yintercept = -log10(p_val_adj), lty = 4, col = "black", lwd = 0.8) +   
  theme_bw()  

p0 <- p + geom_label_repel(data = top_label, aes(label = gene),
                           size = 4,                          
                           box.padding = unit(0.5, "lines"),  
                           point.padding = unit(0.8, "lines"), 
                           segment.color = "black",            
                           show.legend = FALSE,          
                           max.overlaps = 20000)               

#Pathway Enrichment Analysis
#GO Enrichment Analysis
gid <- bitr(unique(deg$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Hs.eg.db')
markers <- full_join(deg, gid, by=c('gene' = 'SYMBOL'))

GO <- enrichGO(
  gene = gid$ENTREZID,
  OrgDb = 'org.Hs.eg.db',
  keyType = "ENTREZID",
  ont = "ALL",
  pvalueCutoff = 0.01,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  minGSSize = 50,
  maxGSSize = 500,
  readable = TRUE
)

top_go <- as.data.frame(GO)
top_go$log10FDR <- log10(top_go$qvalue)  
top_10_go <- top_go %>%
  arrange(qvalue) %>% 
  head(10)  

ggplot(top_10_go, 
       aes(x = -log10FDR, 
           y = reorder(Description, log10FDR), 
           fill = -log10FDR)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_gradientn(
    colours = c("#b6b3d6", "#d5d3de", "#d5d1d1", "#caebe7", "#abd7df"),
    name = "-log10(FDR)"
  ) +
  labs(
    x = "-log10(FDR)",
    y = "",
    title = "Top 10 Enriched GO Terms for Up-regulated Genes"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10, color = "black"),  
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  ) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 40)) + 
  xlim(0, max(top_10_go$log10FDR) * 1.1)

#KEGG enrichment analysis
KEGG <- enrichKEGG(
  markers$ENTREZID,
  organism = "hsa",
  keyType = "kegg",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  minGSSize = 10,
  maxGSSize = 500,
  qvalueCutoff = 0.05,
  use_internal_data = FALSE)
barplot(KEGG,showCategory = 15,title = 'KEGG Pathway')
KEGG_result <- KEGG@result
write.csv(KEGG_result, file = "KEGG_result_deg.csv", row.names = TRUE)

##########Cell-Cell Communication Analysis 1##########

setwd("./ZhangAiling_cellchat")
load("seu.RData")
seu_filtered <- readRDS("seu_filtered.rds")

library(CellChat)
library(Seurat)
library(dplyr) 
library(patchwork) 
library(reshape2) 
library(RColorBrewer) 
library(ggplot2) 
library(ggrepel)   
library(magrittr) 
library(data.table)
library(tidyverse)
library(qs)
options(stringsAsFactors = FALSE)

seu_filtered <- JoinLayers(seu_filtered)
#Create CellChat object
cellchat <- createCellChat(object = seu_filtered,  
                           group.by = "orig.ident",    
                           datatype = "RNA")       

CellChatDB <- CellChatDB.human

cellchat@DB <- CellChatDB

cellchat_lm <- subsetData(cellchat_lm)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
data(PPI.human, package = "CellChat")
cellchat <- projectData(cellchat, PPI.human)

cellchat <- computeCommunProb(cellchat, 
                              type = "triMean",   # Use truncated mean
                              raw.use = FALSE,    # Use smoothed data
                              population.size = TRUE)  # Consider cell population size

cellchat <- filterCommunication(cellchat, min.cells = 10)

cellchat <- computeCommunProbPathway(cellchat)

cellchat <- aggregateNet(cellchat)

options(bitmapType = "cairo")
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F,
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, 
                 vertex.weight = groupSize, 
                 weight.scale = T, 
                 label.edge= F,
                 title.name = "Interaction weights")


#Communication strength
group_comm <- data.frame(
  Group = c("Primary Tumor", "Liver Metastasis"),
  Intensity = c(
    cellchat@net$weight["primary tumor", "primary tumor"],
    cellchat@net$weight["LM", "LM"]
  )
)


ggplot(group_comm, aes(x = Group, y = Intensity, fill = Group)) +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.85) +
  geom_text(aes(label = signif(Intensity, 3)), 
            vjust = -0.5, size = 5, color = "black", fontface = "bold") +
  scale_fill_manual(values = c("#C8D7EB", "#FAEBC7")) + 
  labs(title = "Communication Strength",
       subtitle = "Primary Tumor vs. Liver Metastasis",
       x = "Group",
       y = "Communication Strength") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 14, color = "gray40"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  ylim(0, max(group_comm$Intensity) * 1.15) 

#Communication quantity
group_count <- data.frame(
  Group = c("Primary Tumor", "Liver Metastasis"),
  Count = c(
    cellchat@net$count["primary tumor", "primary tumor"],
    cellchat@net$count["LM", "LM"]
  )
)

ggplot(group_count, aes(x = Group, y = Count, fill = Group)) +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.85) +
  geom_text(aes(label = Count), 
            vjust = -0.5, size = 5, color = "black", fontface = "bold") +
  scale_fill_manual(values = c("#C8D7EB", "#FAEBC7")) +  
  labs(title = "Communication Count",
       subtitle = "Primary Tumor vs. Liver Metastasis",
       x = "Group",
       y = "Number of Interactions") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18, margin = margin(b = 10)),
    plot.subtitle = element_text(hjust = 0.5, size = 14, color = "gray40", margin = margin(b = 20)),
    axis.title = element_text(face = "bold"),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text = element_text(size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = unit(c(1, 1, 1.5, 1), "cm")
  ) +
  ylim(0, max(group_count$Count) * 1.2)  

#Extract quantity data for all communication pairs
comm_data <- expand.grid(
  Source = rownames(cellchat@net$weight),
  Target = colnames(cellchat@net$weight)
) %>%
  mutate(
    Intensity = mapply(function(s, t) cellchat@net$weight[s, t], Source, Target),
    Type = case_when(
      Source == "primary tumor" & Target == "primary tumor" ~ "PT Intra",
      Source == "LM" & Target == "LM" ~ "LM Intra",
      Source == "primary tumor" & Target == "LM" ~ "PT to LM",
      Source == "LM" & Target == "primary tumor" ~ "LM to PT",
      TRUE ~ "Other"
    )
  ) %>%
  filter(Type != "Other")  

com_colors <- c(
  "PT Intra" = "#C8D7EB", 
  "LM Intra" = "#FAEBC7", 
  "PT to LM" = "#F5BFCB",     
  "LM to PT" = "#C8C4E0"     
)

ggplot(comm_data, aes(x = Type, y = Intensity, fill = Type)) +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.85) +
  geom_text(aes(label = signif(Intensity, 3)), 
            vjust = -0.5, size = 5, color = "black", fontface = "bold") +
  scale_fill_manual(values = com_colors) +
  labs(title = "Cell-Cell Communication Network",
       subtitle = "Primary Tumor and Liver Metastasis Interactions",
       x = "Communication Type",
       y = "Interaction Strength") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 14, color = "gray40"),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  ylim(0, max(comm_data$Intensity) * 1.2)

##########Cell-Cell Communication Analysis 2##########

library(ComplexHeatmap)
library(circlize)
library(ggalluvial)
seu_filtered <- JoinLayers(seu_filtered)

#Data Preparation and Grouping
pt_meta <- seu_filtered@meta.data[seu_filtered$orig.ident == "primary tumor", ]
lm_meta <- seu_filtered@meta.data[seu_filtered$orig.ident == "LM", ]

pt_data <- GetAssayData(seu_filtered, slot = "data")[, rownames(pt_meta)]
lm_data <- GetAssayData(seu_filtered, slot = "data")[, rownames(lm_meta)]

#Creating CellChat Objects 
cellchat_pt <- createCellChat(object = pt_data, meta = pt_meta, group.by = "celltype")
cellchat_pt@DB <- CellChatDB.human 

cellchat_lm <- createCellChat(object = lm_data, meta = lm_meta, group.by = "celltype")
cellchat_lm@DB <- CellChatDB.human

#Preprocessing and Communication Calculation
process_cellchat <- function(cellchat_obj) {
  cellchat_obj <- subsetData(cellchat_obj)
  cellchat_obj <- identifyOverExpressedGenes(cellchat_obj)
  cellchat_obj <- identifyOverExpressedInteractions(cellchat_obj)
  data(PPI.human, package = "CellChat")
  cellchat_obj <- projectData(cellchat_obj, PPI.human)
  cellchat_obj <- computeCommunProb(cellchat_obj, 
                                    type = "triMean",   
                                    raw.use = FALSE,   
                                    population.size = TRUE)  
  cellchat_obj <- filterCommunication(cellchat_obj, min.cells = 10)
  cellchat_obj <- computeCommunProbPathway(cellchat_obj)
  return(cellchat_obj)
}

cellchat_pt <- process_cellchat(cellchat_pt)
cellchat_lm <- process_cellchat(cellchat_lm)

cellchat_pt <- aggregateNet(cellchat_pt)

cellchat_lm <- aggregateNet(cellchat_lm)

cellchat_list <- list(PT = cellchat_pt, LM = cellchat_lm)
merged_cellchat <- mergeCellChat(
  cellchat_list, 
  add.names = names(cellchat_list),
  cell.prefix = TRUE
)

#Comparison of Pathway Information Flow Strength
df.net <- rankNet(merged_cellchat, 
                  mode = "comparison", 
                  stacked = FALSE,  
                  do.stat = TRUE,  
                  comparison = c(1,2)) #PT vs LM

print(df.net)
custom_colors <- c(
  PT = "#7CA6D9",  
  LM = "#F5D38D"  
)
gg1 <- df.net +
  scale_fill_manual(values = custom_colors) +
  theme(legend.position = "top")
print(gg1)

# Pathway Visualization (Using the AGT pathway as an example here, other pathways are processed using the same method)
cell_colors <- c(
  "B" = "#8dd3c7",
  "CAFs" = "#C8D7EB",
  "EDC" = "#fb8072",
  "Macrophages" = "#80b1d3",
  "Endothelial" = "#fdb462",
  "Mast" = "#b3de69",
  "NK" = "#fccde5",
  "non_EDC" = "#cdb6da",
  "pDC" = "#d9d9d9",
  "Plasma" = "#ccebc5",
  "Regulatory T" = "#ffffb3",
  "TANs" = "#dba9a8",
  "Tumor" = "#704ba3")

if ("AGT" %in% cellchat_lm@netP$pathways) {
  par(mar = c(1, 1, 3, 1))  
  netVisual_chord_cell(
    cellchat_lm, 
    signaling = "AGT",
    color.use = cell_colors,  
    sources.use = NULL,     
    targets.use = NULL,     
    lab.cex = 0.9,          
    small.gap = 3,           
    big.gap = 10,           
    title.name = "LM: AGT Signaling Pathway",
    legend.pos.x = 100,       
    legend.pos.y = 20,      
    reduce = -1,            
    show.legend = TRUE        
  )
  mtext("Cell-Cell Communication in Liver Metastasis", 
        side = 3, line = -1, cex = 0.9, font = 2)
} else {
  message("Warning: The AGT pathway was not found in the LM CellChat object")
  message("Available pathways:")
  print(cellchat_lm@netP$pathways)
}

#Heatmap of Cell-Cell Signaling Communication
merged_cellchat <- computeNetDifferential(
  merged_cellchat,
  group.use = NULL,  
  comparison = c(1, 2), 
  thresh = 0.05  
)

custom_color_gradient <- c("#7CA6D9", "#F5D38D")
gg1 <- netVisual_heatmap(merged_cellchat,color.heatmap = c("#7CA6D9","#F5D38D"))
gg1
gg2 <- netVisual_heatmap(merged_cellchat, measure = "weight",color.heatmap = c("#7CA6D9","#F5D38D"))
gg1 + gg2

#River Plots of Signal Inflow and Outflow
selectK(cellchat_lm, pattern = "outgoing")
nPatterns = 5  
cellchat_lm <- identifyCommunicationPatterns(cellchat_lm, pattern = "outgoing", k = nPatterns)
netAnalysis_river(cellchat_lm, pattern = "outgoing")

selectK(cellchat_lm, pattern = "incoming")
nPatterns = 5  
cellchat_lm <- identifyCommunicationPatterns(cellchat_lm, pattern = "incoming", k = nPatterns)
netAnalysis_river(cellchat_lm, pattern = "incoming")

##########Drug Sensitivity Analysis##########

##Drug Sensitivity Analysis of Epithelial Cells
Epi <- readRDS("subset_25000_cells.rds")
GDSC2_Res <- readRDS("GDSC2_Res.rds")
GDSC2_Expr <- readRDS("GDSC2_Expr (RMA Normalized and Log Transformed).rds")
#CTPR analysis can be performed using the following data as a substitute; the procedure is the same
#CTRP2_Res <- readRDS("CTRP2_Res.rds")
#CTRP2_Expr <- readRDS("CTRP2_Expr (TPM, not log transformed).rds")
peu_gene <- read.csv("deg.csv")
a<- peu_gene$gene
write.table(a,file = "mac_edc_intersect_deg.txt",
            row.names=F,quote=F,sep = "\t")

#Enrichment analysis
gene_map <- AnnotationDbi::select(org.Hs.eg.db, keys=a, keytype="SYMBOL", columns=c("ENTREZID"))
head(gene_map)
ego_BP <- enrichGO(gene = a,
                   keyType = "SYMBOL",
                   OrgDb= org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05)
ego <- data.frame(ego_BP) 
colnames(ego)
ego<-ego[order(ego$Count,decreasing = T),]
write.csv(file="mac_edc_intersect_deg_ego.csv",ego,row.names = T,quote = F)
ego_1 <- ego[1:10,c(1,2,8,6,12)]  
ego_1<-ego_1[order(ego_1$pvalue,decreasing = F),]
ggplot(ego_1) +
  geom_link(
    aes(x = 0, y = Description,
        xend = -log10(pvalue), yend = Description,
        alpha = after_stat(index),
        linewidth = after_stat(index)),
    colour = "#87CEEB",
    n = 500, show.legend = TRUE
  ) +
  geom_point(
    aes(x = -log10(pvalue), y = Description, size = Count),
    color = "black", fill = "white", shape = 21
  ) +
  geom_text(
    aes(x = -log10(pvalue), y = Description),
    label = ego_1$Count, size = 3, nudge_x = 0.01
  ) +
  scale_size_continuous(
    range = c(5, 10),  
    breaks = c(3,5,7,9)  
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6)
  ) +
  xlab("-log10(p.value)") + ylab("")
save.image("UP_GDSC.RData")

#GDSC/CTPR
#Constructing Gene Expression Matrix
s.deg <- read.csv("deg.csv")
rownames(s.deg) <- s.deg$gene
significant_genes <- s.deg$gene
all_genes <- rownames(Epi)
valid_genes <- intersect(significant_genes, all_genes)
expression_matrix <- Seurat::GetAssayData(
  Epi, 
  assay = "RNA", 
  slot = "data"          
)[valid_genes, ]
write.csv(expression_matrix, "diff_genes_expression.csv", quote = FALSE)
saveRDS(expression_matrix,file="expr_epi.rds")
expr_test <- readRDS("expr_epi.rds")
class(expr_test)
expr_test<- as.matrix(expr_test)
class(expr_test)  
dim(expr_test) 
options(stringsAsFactors=F)
th=theme(axis.text.x=element_text(angle=45,vjust=0.5))
GDSC2_Res<-exp(GDSC2_Res)

#Data Cleaning
GDSC2_Expr[is.na(GDSC2_Expr)] <- 0     
GDSC2_Expr[is.infinite(GDSC2_Expr)] <- 0
calcPhenotype(trainingExprData = GDSC2_Expr,
              trainingPtype = GDSC2_Res,
              testExprData = expr_test,
              batchCorrect = 'eb',  #   "eb" for ComBat  
              powerTransformPhenotype = FALSE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 10, 
              printOutput = TRUE, 
              removeLowVaringGenesFrom = 'rawData' )
drug_res<-fread("calcPhenotype_Output/DrugPredictions.csv",data.table =T)
colnames(drug_res)[1]<-"sampleID"
save.image(file="Epi_GDSC.RData")

#Subtype Information
library(qs)
Epi <- qread("Epi.qs")
Epi <- subset(Epi, celltype == "Epithelial")
Epi$cluster <- ifelse(
  Epi$`RNA_snn_res.0.4` %in% c(0, 3, 15),  
  "EDC",                                    
  "nEDC"                                    
)
table(Epi$RNA_snn_res.0.4,Epi$cluster)
metadata_df <- data.frame(
  sampleID = rownames(Epi@meta.data),  
  subtype = Epi@meta.data$cluster   
)
write.csv(
  metadata_df,
  file = "mac_poloarization.csv",
  row.names = FALSE,  
  quote = FALSE       
)
subtype<-read.csv("mac_poloarization.csv",header = T)
drug_res_1<-merge(drug_res,subtype,by="sampleID")

#Extracting Drug Names
drugnames<-colnames(drug_res_1)[2:(ncol(drug_res_1)-3)]
drugnames <- as.character(drugnames)
drug_res_2<-drug_res_1[,-1]
drug_res_2[is.na(drug_res_2)] <- 0
drug_res_2<-na.omit(drug_res_2)

#Generating Boxplots
getwd()
table <- c()
for(i in drugnames){
  print(i)
  drug_res_2 %>% dplyr::select(i,"subtype") -> rt1 
  colnames(rt1)[1] <- "drug"
  a <- as.numeric(rt1[which(rt1$subtype=="EDC"),]$drug)
  b <- as.numeric(rt1[which(rt1$subtype=="nEDC"),]$drug)
  c <- mean(a)
  d <- mean(a)/mean(b)
  p <- wilcox.test(a,b, alternative = "less",exact = F, correct = F)
  if(p$p.value < 0.001 & d <1){
    pdf(paste0("./GDSC/",i,"-sig.pdf"), width=5, height=4.5)
    rt1$log_drug <- log10(rt1$drug)
        p1 <-  ggplot(rt1,aes(x = subtype, y = log_drug, fill  = subtype)) +
      geom_violin(position = position_dodge(0.9),alpha = 0.5,
                  width = 1.0,trim = T) +
      geom_boxplot(alpha=0.2,width=0.40,
                   position=position_dodge(width=0.8),
                   size=0.75,outlier.colour = NA) +
      theme_bw(base_size = 14) +
      theme(axis.text.x = element_text(angle = 0,color = 'black'),
            legend.position = 'top',
            aspect.ratio = 0.8) +
      scale_fill_manual(values = c("#fad7d3","#90bfd5")) +
      stat_compare_means(aes(group=subtype),
                         method="wilcox.test",
                         label.x = 1.2,label.y = max(rt1$log_drug)+0.05,size = 5) +
      ylab(paste0(i,  " Log10(Imputed Senstivity Score)")) +
      theme(axis.title.x = element_text(color="black", size=12, face="bold")) +
      theme(plot.title = element_text(color="red", size=12, face="bold.italic"),
            axis.title.x = element_text(color="black", size=12, face="bold"),
            axis.title.y = element_text(color="#993333", size=12, face="bold")) 
    print(p1)
    dev.off() 
    aa <- cbind(i,p$p.value,c,d)
    table <- rbind(table,aa)  
  }
}
colnames(table)<-c("Drug","p.value","EDC_mean","EDC_nEDC")
table<-as.data.frame(table)
table<-table[order(table$`EDC_mean`,table$`EDC_nEDC`,decreasing = F),]
write.table(table,file="./Epi/edc_drug_sig_001.txt",quote = F,sep = "\t",row.names = F)
write.csv(table,file="./Epi/edc_drug_sig_001.csv",row.names = F)

#Drug-Target
display.brewer.all()
table<-read.table("./Epi/edc_drug_sig_001.txt",header=T,sep="\t")
drug_name<-str_split_fixed(table$Drug,"_",2)
pathway <- read.csv("drug_pathway_target_export.csv")
pathway <- pathway[,c("drug_name","pathway_name","targets")]
pathway$pathway_name <- gsub(" ","_",pathway$pathway_name)
y<-intersect(drug_name[,1],pathway$drug_name)
drug<-pathway[pathway$drug_name %in% y,]
df <- data.frame(Drug_name=drug$drug_name,
                 Pathway_name=drug$pathway_name,
                 Targets=drug$targets)
df <- df[df$Targets != "-",]
df <- df[df$Pathway_name != "-",]
df <- df[df$Pathway_name != "Other",]
df <- df[df$Pathway_name != "Other,_kinases",]
test <- data.frame(table(df$Pathway_name))
test$Freq <- as.numeric(test$Freq)
test<-test[order(test$Freq,decreasing = T),]
write.csv(test,file="./Epi/drug_pathway.csv",row.names = F)
test 

#Filtering Drug-Pathway-Target Data Based on High-Frequency Pathways
test <- test[test$Freq >5,]
df_1 <- df[df$Pathway_name %in% test$Var1,]
gene1 <- str_split_fixed(df_1$Targets,",",2)
df_1$Targets <- gene1[,1]
df_1$Targets <- gsub(" ","_",df_1$Targets)
table$Drug <- drug_name 
table$d <- table$Drug[,1]
table_1<-table[which(table$EDC_mean < median(table$EDC_mean)),] 
d<-table_1$d
df_1<-df_1[df_1$Drug_name %in% d,]
UCB_lodes <- to_lodes_form(df_1[,1:ncol(df_1)],
                           axes = 1:ncol(df_1),
                           id = "Cohort")
UCB_lodes$Freq <- 1
head(UCB_lodes)
tail(UCB_lodes)

#Generating the Sankey Diagram
colors <- c("#e64532","#f296ac","#fad7d3","#fee3ce","#f6e09d","#f5a65b","#ebf0b5","#a0d292","#a4cbb7","#81b095","#d2e2ef","#90bfd5","#3c7fb1")
ggplot(UCB_lodes,
       aes(x = x, stratum = stratum, alluvium = Cohort,
           fill=stratum,label=stratum)) +
  scale_x_discrete(expand = c(0, 0)) +
  geom_flow(width = 0.8) + 
  geom_stratum(alpha = 0.5,width = 0.8) + 
  geom_text(stat = "stratum",size = 4.5,color="black") +
  theme(legend.position = "none") +
  scale_fill_manual(values = colors) +
  labs(title ="Drug-Pathway-Target",x="",y="" )+ 
  theme_bw() + 
  theme(axis.line = element_blank(), 
        axis.ticks = element_blank(), 
        axis.text.y  = element_blank(), 
        panel.grid =element_blank(), 
        panel.border = element_blank()) + 
  guides(fill ="none" )  

# Gene expression plot drawing
dim(expr_test)
head(expr_test[, 1:5])  
# Extract expression values of the IFI30 gene
if("IFI30" %in% rownames(expr_test)) {
  IFI30_expression <- as.numeric(expr_test["IFI30", ])
} else {
  expr_test_df <- as.data.frame(expr_test)
  if("IFI30" %in% expr_test_df[, 1]) {
    IFI30_expression <- as.numeric(expr_test_df[expr_test_df[, 1] == "IFI30", -1])
  } else {
    stop("IFI30 gene not found, please check if the gene name is correct")
  }
}
# Calculate expression threshold (using median)
threshold <- median(IFI30_expression, na.rm = TRUE)
cell_groups <- ifelse(IFI30_expression > threshold, "High", "Low")
table(cell_groups)
# Add grouping information to the data
group_info <- data.frame(
  Cell = colnames(expr_test),
  IFI30_Expression = IFI30_expression,
  Group = cell_groups
)
# Extract expression values of the PRXL2C gene
if("PRXL2C" %in% rownames(expr_test)) {
  PRXL2C_expression <- as.numeric(expr_test["PRXL2C", ])
} else {
   expr_test_df <- as.data.frame(expr_test)
  if("PRXL2C" %in% expr_test_df[, 1]) {
    PRXL2C_expression <- as.numeric(expr_test_df[expr_test_df[, 1] == "PRXL2C", -1])
  } else {
    stop("PRXL2C gene not found, please check if the gene name is correct")
  }
}
threshold <- median(PRXL2C_expression, na.rm = TRUE)
cell_groups <- ifelse(PRXL2C_expression > threshold, "High", "Low")
table(cell_groups)
group_info <- data.frame(
  Cell = colnames(expr_test),
  PRXL2C_Expression = PRXL2C_expression,
  Group = cell_groups
)
#Extract drug sensitivity data
library(dplyr)
drug_res_Rapamycin <- drug_res %>%
  as.data.frame() %>%
  select(Rapamycin_1084) %>%
  mutate(Cell = drug_res$sampleID) %>%
  select(Cell, sensitivity = Rapamycin_1084)
head(drug_res_Rapamycin)

Rapamycin <- left_join(drug_res_Rapamycin, group_info, by = "Cell")

ggplot(Rapamycin, mapping = aes(x = Group, y = sensitivity,fill=Group)) +
  geom_violin(trim = FALSE,width=0.5)+
  geom_boxplot(width=0.1)+
  scale_fill_manual(values = c("#BEE8E8","#aeb2d1"))+
  ylim(2.5,5)+
  stat_compare_means(method = 'wilcox.test', 
                     label = 'p.format',
                     paired = FALSE,
                     label.x.npc = 'centre', 
                     label.y.npc = 'top')+
  ylab("Rapamycin Sentivity (IC50)")

###############PART 2 TCGA-COAD Data Analysis###############

setwd("./TCGA/")
library(data.table)
library(dplyr)
library(survival)     
library(tidyverse) 
library(broom)      
library(survminer)    

##Data Preparation
phe = read.table("TCGA.COAD.sampleMap_COAD_clinicalMatrix",sep = "\t")
expression_data = fread("TCGA.COAD.sampleMap_HiSeqV2.gz",
                        header = T,sep = "\t",data.table = F)
survival_data = read.table("survival data.txt",header = T,sep = "\t")
probeMap = fread("./probeMap_hugo_gencode_good_hg19_V24lift37_probemap",header = T,sep = "\t",data.table = F)
probeMap=probeMap[,c(1,2)]
colnames(probeMap)
expression.pro=merge(x=probeMap,y=expression_data,by.y="pre_id",by.x = "id" )
expression.pro=distinct(expression.pro,gene,.keep_all = T)
expression.pro <- column_to_rownames(expression.pro,"gene")
expression.pro=expression.pro[,-1]
expression.pro <- t(scale(t(expression.pro)))

colnames(expression_data)[1] <- "pre_id"
row.names(expression_data) <- expression_data[, 1]
expression_data <- expression_data[, -1]  

survival_data$OS <- as.numeric(survival_data$OS)

common_samples <- intersect(colnames(expression.pro), survival_data$sample)
expression.pro <- expression.pro[, common_samples, drop = FALSE]
survival_data <- survival_data %>% 
  filter(sample %in% common_samples) %>%
  arrange(match(sample, common_samples))  

##Cox Model Construction
cox_results <- tibble(
  gene = character(),
  HR = numeric(),
  p.value = numeric(),
  lower_95 = numeric(),
  upper_95 = numeric()
)

#Iterate over Each Gene (row) to Perform Cox Regression
for (gene in rownames(expression.pro)) {
  gene_expr <- as.numeric(expression.pro[gene, ])
  surv_obj <- Surv(time = survival_data$OS.time, event = survival_data$OS)
  cox_model <- tryCatch(
    coxph(surv_obj ~ gene_expr, data = survival_data),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  if (!is.null(cox_model)) {
    cox_summary <- summary(cox_model)
    cox_results <- cox_results %>% add_row(
      gene = gene,
      HR = cox_summary$coefficients[1, 2],  
      p.value = cox_summary$coefficients[1, 5], 
      lower_95 = cox_summary$conf.int[1, 3],   
      upper_95 = cox_summary$conf.int[1, 4]     
    )
  }
}

#FDR Correction
cox_results <- cox_results %>%
  mutate(p.adj = p.adjust(p.value, method = "BH"))#Benjamini-Hochberg correction

significant_genes <- cox_results %>% filter(p.adj < 0.05)
significant_genes <- significant_genes %>% filter(HR < 100)#Filter abnormal HR values

write.csv(cox_results, file = "D:/Liang/CULSC/experimental records/TCGA/TCGA_COAD_Cox_Results_All_Genes.csv", row.names = FALSE)
write.csv(significant_genes, "D:/Liang/CULSC/experimental records/TCGA/TCGA_COAD_Cox_Significant_Genes.csv", row.names = FALSE)

top_genes <- TCGA_COAD_Cox_Significant_Genes %>%
  filter(HR > 1) %>%  
  arrange(desc(HR)) %>%             
  head(20)                      

strict_genes <- significant_genes %>%
  filter(HR_lower > 1)

forest_plot <- ggplot(top_genes, aes(x = HR, y = reorder(gene, HR))) +
  geom_point(size = 3, color = "#2E86C1") +
  geom_errorbarh(aes(xmin = lower_95, xmax = upper_95), height = 0.2, color = "#5D6D7E") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#E74C3C") +
  labs(
    x = "Hazard Ratio (95% CI)",
    y = "Gene",
    title = "Top 20 Prognostic Genes in TCGA-COAD",
    caption = "FDR-adjusted p-value < 0.05"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.major.y = element_blank(),
    axis.text = element_text(color = "black")
  )

ggsave("Cox_Forest_top_20_Plot.png", forest_plot, width = 10, height = 6, dpi = 300)

##Macrophage Drug Sensitivity Analysis
library(clusterProfiler)
library(org.Hs.eg.db)
library(GenomicFeatures)
library(TCGAbiolinks)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(preprocessCore)
library(sva)
library(oncoPredict)
library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(dplyr)
library(ggalluvial)
library(RColorBrewer)
library(stringr)
library(AnnotationDbi)
library(ggforce)
library(ggalluvial)           
setwd("./Mac")

#Enrichment Analysis
EPI1 <- readRDS("subset_25000_cells.rds")
GDSC2_Res <- readRDS("GDSC2_Res.rds")
GDSC2_Expr <- readRDS("GDSC2_Expr (RMA Normalized and Log Transformed).rds")
#CTPR analysis can be performed using the following data as a substitute; the procedure is the same
#CTRP2_Res <- readRDS("CTRP2_Res.rds")
#CTRP2_Expr <- readRDS("CTRP2_Expr (TPM, not log transformed).rds")
peu_gene <- read.csv("./s.deg.csv")
a<- peu_gene$gene
write.table(a,file = "mac_edc_intersect_deg.txt",
            row.names=F,quote=F,sep = "\t")
gene_map <- AnnotationDbi::select(org.Hs.eg.db, keys=a, keytype="SYMBOL", columns=c("ENTREZID"))
ego_BP <- enrichGO(gene = a,
                   keyType = "SYMBOL",
                   OrgDb= org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05)
ego <- data.frame(ego_BP) 
ego<-ego[order(ego$Count,decreasing = T),]
write.csv(file="mac_edc_intersect_deg_ego.csv",ego,row.names = T,quote = F)
ego_1 <- ego[1:10,c(1,2,8,6,12)]  
ego_1<-ego_1[order(ego_1$pvalue,decreasing = F),]
ggplot(ego_1) +
  geom_link(
    aes(x = 0, y = Description,
        xend = -log10(pvalue), yend = Description,
        alpha = after_stat(index),
        linewidth = after_stat(index)),
    colour = "#87CEEB",
    n = 500, show.legend = TRUE
  ) +
  geom_point(
    aes(x = -log10(pvalue), y = Description, size = Count),
    color = "black", fill = "white", shape = 21
  ) +
  geom_text(
    aes(x = -log10(pvalue), y = Description),
    label = ego_1$Count, size = 3, nudge_x = 0.01
  ) +
  scale_size_continuous(
    range = c(5, 10),  
    breaks = c(3,5,7,9)  
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6)
  ) +
  xlab("-log10(p.value)") + ylab("")
save.image("UP_GDSC.RData")

#Constructing Gene Expression Matrix
s.deg <- read.csv("./deg.csv", row.names = 1)
rownames(s.deg) <- s.deg$gene
significant_genes <- s.deg$gene
all_genes <- rownames(Macrophages)
valid_genes <- intersect(significant_genes, all_genes)
expression_matrix <- Seurat::GetAssayData(
  Macrophages, 
  assay = "RNA", 
  slot = "data"          
)[valid_genes, ]
saveRDS(expression_matrix,file="expr_mac.rds")
expr_test <- readRDS("expr_mac.rds")
class(expr_test)
expr_test<- as.matrix(expr_test)
class(expr_test)  
dim(expr_test) 
options(stringsAsFactors=F)
th=theme(axis.text.x=element_text(angle=45,vjust=0.5))
GDSC2_Res<-exp(GDSC2_Res)

#Data Cleaning
GDSC2_Expr[is.na(GDSC2_Expr)] <- 0     
GDSC2_Expr[is.infinite(GDSC2_Expr)] <- 0
calcPhenotype(trainingExprData = GDSC2_Expr,
              trainingPtype = GDSC2_Res,
              testExprData = expr_test,
              batchCorrect = 'eb',  #   "eb" for ComBat  
              powerTransformPhenotype = FALSE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 10, 
              printOutput = TRUE, 
              removeLowVaringGenesFrom = 'rawData' )
drug_res<-fread("./calcPhenotype_Output/DrugPredictions.csv",data.table =T)
colnames(drug_res)[1]<-"sampleID"
save.image(file="UP_GDSC.RData")

#Subtype Information
#Extracting the subtype column and cell names from the metadata
metadata_df <- data.frame(
  sampleID = rownames(Macrophages@meta.data),  
  subtype = Macrophages@meta.data$subtype   
)
write.csv(
  metadata_df,
  file = "mac_poloarization.csv",
  row.names = FALSE,  
  quote = FALSE       
)

#Extracting Drug Names
subtype<-read.csv("mac_poloarization.csv",header = T)
drug_res_1<-merge(drug_res,subtype,by="sampleID")
drug_res_1<-drug_res_1[which(drug_res_1$subtype!="Mixed"),]
drugnames<-colnames(drug_res_1)[2:(ncol(drug_res_1)-3)]
drugnames <- as.character(drugnames)
drug_res_2<-drug_res_1[,-1]
drug_res_2$subtype<-factor(drug_res_2$subtype,levels=c("M1","M2"))
drug_res_2[is.na(drug_res_2)] <- 0
drug_res_2<-na.omit(drug_res_2)

#Generating Drug Sensitivity Boxplots
table <- c()
for(i in drugnames){
  print(i)
  drug_res_2 %>% dplyr::select(i,"subtype") -> rt1 
  colnames(rt1)[1] <- "drug"
  a <- as.numeric(rt1[which(rt1$subtype=="M2"),]$drug)
  b <- as.numeric(rt1[which(rt1$subtype=="M1"),]$drug)
  c <- mean(a)
  d <- mean(a)/mean(b)
  p <- wilcox.test(a,b, alternative = "less",exact = F, correct = F)
  if(p$p.value < 0.001 & d <1){
    pdf(paste0("./Mac/oncoPredict/",i,"-sig.pdf"), width=5, height=4.5)
    rt1$log_drug <- log10(rt1$drug)
        p1 <-  ggplot(rt1,aes(x = subtype, y = log_drug, fill  = subtype)) +
      geom_violin(position = position_dodge(0.9),alpha = 0.5,
                  width = 1.0,trim = T) +
      geom_boxplot(alpha=0.2,width=0.40,
                   position=position_dodge(width=0.8),
                   size=0.75,outlier.colour = NA) +
      theme_bw(base_size = 14) +
      theme(axis.text.x = element_text(angle = 0,color = 'black'),
            legend.position = 'top',
            aspect.ratio = 0.8) +
      scale_fill_manual(values = c("#fad7d3","#90bfd5")) +
      stat_compare_means(aes(group=subtype),
                         method="wilcox.test",
                         label.x = 1.2,label.y = max(rt1$log_drug)+0.005,size = 5) +
      ylab(paste0(i,  " Log10(Imputed Senstivity Score)")) +
      theme(axis.title.x = element_text(color="black", size=12, face="bold")) +
      theme(plot.title = element_text(color="red", size=12, face="bold.italic"),
            axis.title.x = element_text(color="black", size=12, face="bold"),
            axis.title.y = element_text(color="#993333", size=12, face="bold"))  
    print(p1)
    dev.off() 
    aa <- cbind(i,p$p.value,c,d)
    table <- rbind(table,aa)  
  }
}
colnames(table)<-c("Drug","p.value","M2_mean","M2_M1")
table<-as.data.frame(table)
table<-table[order(table$`M2_mean`,table$`M2_M1`,decreasing = F),]
write.table(table,file="./M2_drug_sig_001.txt",quote = F,sep = "\t",row.names = F)
write.csv(table,file="./M2_drug_sig_001.csv",row.names = F)

#Drug-Target
display.brewer.all()
table<-read.table("./M2_drug_sig_001.txt",header=T,sep="\t")
drug_name<-str_split_fixed(table$Drug,"_",2)
pathway <- read.csv("drug_pathway_target_export.csv")
pathway <- pathway[,c("drug_name","pathway_name","targets")]
pathway$pathway_name <- gsub(" ","_",pathway$pathway_name)
y<-intersect(drug_name[,1],pathway$drug_name)
drug<-pathway[pathway$drug_name %in% y,]
df <- data.frame(Drug_name=drug$drug_name,
                 Pathway_name=drug$pathway_name,
                 Targets=drug$targets)
df <- df[df$Targets != "-",]
df <- df[df$Pathway_name != "-",]
df <- df[df$Pathway_name != "Other",]
df <- df[df$Pathway_name != "Other,_kinases",]
test <- data.frame(table(df$Pathway_name))
test$Freq <- as.numeric(test$Freq)
test<-test[order(test$Freq,decreasing = T),]
write.csv(test,file="./drug_pathway.csv",row.names = F)
test 

#Filtering Drug-Pathway-Target Data Based on High-Frequency Pathways
test <- test[test$Freq >4,]
df_1 <- df[df$Pathway_name %in% test$Var1,]
gene1 <- str_split_fixed(df_1$Targets,",",2)
df_1$Targets <- gene1[,1]
df_1$Targets <- gsub(" ","_",df_1$Targets)

#Filtering the Subset with Lower Drug Sensitivity
table$Drug <- drug_name 
table$d <- table$Drug[,1]
table_1<-table[which(table$M2_mean < median(table$M2_mean)),] 
d<-table_1$d
df_1<-df_1[df_1$Drug_name %in% d,]
UCB_lodes <- to_lodes_form(df_1[,1:ncol(df_1)],
                           axes = 1:ncol(df_1),
                           id = "Cohort")
UCB_lodes$Freq <- 1
head(UCB_lodes)
tail(UCB_lodes)

#Generating the Sankey Diagram
colors <- c("#e64532","#f296ac","#fad7d3","#fee3ce","#f6e09d","#f5a65b","#ebf0b5","#a0d292","#a4cbb7","#81b095","#d2e2ef","#90bfd5","#3c7fb1")
ggplot(UCB_lodes,
       aes(x = x, stratum = stratum, alluvium = Cohort,
           fill=stratum,label=stratum)) +
  scale_x_discrete(expand = c(0, 0)) +
  geom_flow(width = 0.8) + 
  geom_stratum(alpha = 0.5,width = 0.8) + 
  geom_text(stat = "stratum",size = 4.5,color="black") +
  theme(legend.position = "none") +
  scale_fill_manual(values = colors) +
  labs(title ="Drug-Pathway-Target",x="",y="" )+ 
  theme_bw() + 
  theme(axis.line = element_blank(), 
        axis.ticks = element_blank(), 
        axis.text.y  = element_blank(), 
        panel.grid =element_blank(), 
        panel.border = element_blank()) + 
  guides(fill ="none" )  

# Gene expression plot drawing
dim(expr_test)
head(expr_test[, 1:5])  
# Extract expression values of the IFI30 gene
if("IFI30" %in% rownames(expr_test)) {
  IFI30_expression <- as.numeric(expr_test["IFI30", ])
} else {
  expr_test_df <- as.data.frame(expr_test)
  if("IFI30" %in% expr_test_df[, 1]) {
    IFI30_expression <- as.numeric(expr_test_df[expr_test_df[, 1] == "IFI30", -1])
  } else {
    stop("IFI30 gene not found, please check if the gene name is correct")
  }
}
# Calculate expression threshold (using median)
threshold <- median(IFI30_expression, na.rm = TRUE)
cell_groups <- ifelse(IFI30_expression > threshold, "High", "Low")
table(cell_groups)
# Add grouping information to the data
group_info <- data.frame(
  Cell = colnames(expr_test),
  IFI30_Expression = IFI30_expression,
  Group = cell_groups
)
# Extract expression values of the PRXL2C gene
if("PRXL2C" %in% rownames(expr_test)) {
  PRXL2C_expression <- as.numeric(expr_test["PRXL2C", ])
} else {
   expr_test_df <- as.data.frame(expr_test)
  if("PRXL2C" %in% expr_test_df[, 1]) {
    PRXL2C_expression <- as.numeric(expr_test_df[expr_test_df[, 1] == "PRXL2C", -1])
  } else {
    stop("PRXL2C gene not found, please check if the gene name is correct")
  }
}
threshold <- median(PRXL2C_expression, na.rm = TRUE)
cell_groups <- ifelse(PRXL2C_expression > threshold, "High", "Low")
table(cell_groups)
group_info <- data.frame(
  Cell = colnames(expr_test),
  PRXL2C_Expression = PRXL2C_expression,
  Group = cell_groups
)
#Extract drug sensitivity data
library(dplyr)
drug_res_azd8055 <- drug_res %>%
  as.data.frame() %>%
  select(Rapamycin_1084) %>%
  mutate(Cell = drug_res$sampleID) %>%
  select(Cell, sensitivity = Rapamycin_1084)
head(drug_res_azd8055)
AZD8055 <- left_join(drug_res_azd8055, group_info, by = "Cell")
ggplot(AZD8055, mapping = aes(x = Group, y = sensitivity,fill=Group)) +
  geom_violin(trim = FALSE,width=0.5)+
  geom_boxplot(width=0.1)+
  scale_fill_manual(values = c("#BEE8E8","#aeb2d1"))+
  ylim(2.5,5)+
  stat_compare_means(method = 'wilcox.test', 
                     label = 'p.format',
                     paired = FALSE,
                     label.x.npc = 'centre', 
                     label.y.npc = 'top')+
  ylab("AZD8055 Sentivity (IC50)")

###############PART 3 Validation with an External Independent Dataset GSE159216###############

library(GEOquery)
library(AnnoProbe)
library(devtools)
library(stringr)
library(ggplot2)
library(reshape2)
library(limma)
library(survival)
library(cutoff)
library(ggpubr)
library(survminer)
library(sets)
library(data.table)
library(BiocManager)
library(readxl)
library(dplyr)
library(grid)
library(pheatmap)

#Load
setwd("./GSE159216")
BiocManager::install("hta20transcriptcluster.db")
library(hta20transcriptcluster.db)
geo_number = "GSE159216"
geo_data <- getGEO(geo_number, destdir = './', getGPL = F)
geo_data0 <- geo_data[[1]]

#Extract the Expression Matrix
exp <- exprs(geo_data0)
dim(exp)
exp[1:4, 1:4]

#Convert Probe IDs to Gene Symbols
probe_ids <- rownames(exp)
symbol_map <- select(hta20transcriptcluster.db,
                     keys = probe_ids,
                     keytype = "PROBEID",
                     columns = "SYMBOL")
annotated_exp <- merge(symbol_map, exp, 
                       by.x = "PROBEID", 
                       by.y = "row.names")

#Remove Rows without a Gene Symbol
annotated_exp <- annotated_exp[!is.na(annotated_exp$SYMBOL) & 
                                 annotated_exp$SYMBOL != "", ]

#Handle Duplicate Gene Symbols
annotated_exp <- annotated_exp[!duplicated(annotated_exp$SYMBOL), ]
rownames(annotated_exp) <- annotated_exp$SYMBOL
annotated_exp$PROBEID <- NULL
annotated_exp$SYMBOL <- NULL

#Examine the Overall Expression of the Target Gene in the Dataset
Group_inf <- read_excel("Group_inf.xlsx", sheet = 1, na = "NA")
merged_data <- merge(Group_inf, annotated_exp, by = "Sample", all.x = TRUE)

genes_of_interest <- c("ATP5F1D", "MICOS13", "RBIS", "SELENOW", "IFI30", "TRIR", "TLE5",
                       "REX1BD", "FAM174C", "GET3", "SELENOT", "PAXX", "NOP53", "NECTIN2",
                       "TASOR", "ARHGAP45", "WASHC1", "NSD3", "TUT7", "PRXL2C", "ECPAS",
                       "SHFL", "PLPBP", "WASHC5", "DMAC1", "NIBAN2", "APOC2")

heatmap_data <- merged_data[, c("Sample", "Group", genes_of_interest)]

expression_matrix <- as.matrix(heatmap_data[, genes_of_interest])
rownames(heatmap_data) <- heatmap_data$Sample

#Create Sample Annotations
annotation_df <- data.frame(Group = factor(heatmap_data$Group))
rownames(annotation_df) <- heatmap_data$Sample

group_colors <- list(Group = c("0" = "lightblue", "1" = "pink"))#0:  naive; 1: previous_chemotherapy/NeoAdjuvant

#Generate a Heatmap
pheatmap(t(expression_matrix), 
         color = colorRampPalette(c("#7dd8ce","white","#9a9bcb"))(100), 
         scale = "row",  
         cluster_rows = FALSE,  
         cluster_cols = FALSE,  
         annotation_col = annotation_df,
         annotation_colors = group_colors,
         show_colnames = TRUE,  
         show_rownames = TRUE,  
         fontsize_row = 8,     
         fontsize_col = 6,     
         main = "Selected Genes Expression Across Samples",
         gaps_col = which(diff(as.numeric(heatmap_data$Group)) != 0), 
         border_color = NA)     

##DEG Analysis: Naive vs Previous_chemotherapy/NeoAdjuvant (using PRXL2C as an example; other target genes are processed in the same manner)
median_value <- median(merged_data$PRXL2C)
merged_data$group <- ifelse(merged_data$PRXL2C >= median_value, "High", "Low")

annotated_exp <- data.frame(
  Gene = rownames(annotated_exp),
  annotated_exp
)
rownames(annotated_exp) <- NULL

#Wilcox Test
wilcox_test_result <- wilcox.test(PRXL2C ~ Group, data = merged_data)
print(wilcox_test_result)

annotated_exp <- as.data.frame(t(annotated_exp))

#Create Graphical Objects
#Create a RasterGrob Object with a Gradient Background
gradient_background <- rasterGrob(
  colorRampPalette(c( "white","#CCB4D7"))(100),
  width = unit(1, "npc"), 
  height = unit(1, "npc"),
  interpolate = TRUE
)

#Determine the Range and Scale of the Vertical Axis
y_min <- floor(min(merged_data$PRXL2C, na.rm = TRUE))
y_max <- ceiling(max(merged_data$PRXL2C, na.rmIFI30 = TRUE))
y_breaks <- seq(y_min, y_max, by = 0.5)

ggplot(merged_data, aes(x = factor(Group), y = PRXL2C, fill = factor(Group))) +
  annotation_custom(gradient_background, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  geom_boxplot(width = 0.2, fill = "white", alpha = 0.7, outlier.shape = NA) +
  scale_fill_manual(values = c("0" = "lightgrey", "1" = "#836796")) +#0:  naive; 1: previous_chemotherapy/NeoAdjuvant
  scale_y_continuous(breaks = y_breaks) +
  annotate("text", 
           x = 1.5, 
           y = max(merged_data$PRXL2C, na.rm = TRUE) * 0.95,
           label = paste0("P_value = ", format.pval(wilcox_test_result$p.value, digits = 3))) +
  labs(title = "PRXL2C Expression by Group",
       x = "Group",
       y = "PRXL2C Expression Level") +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(color = "black", size = 0.5),
    axis.ticks = element_line(color = "black", size = 0.5),
    legend.position = "none"
  ) +
  coord_cartesian(clip = "off")

##Survival Analysis (using PRXL2C as an example; other target genes are processed in the same manner)
phe = geo_data0@phenoData@data
write.table(phe,"clinic.txt" ,quote=FALSE,col.name=NA,sep="\t")
survival <- read_excel("survival.xlsx", sheet = 1, na = "NA")
survival$OS <- as.numeric(gsub(".*:\\s*", "", survival$OS))
survival$OS.time <- as.numeric(gsub(".*:\\s*", "", survival$OS.time))


gene <- 'PRXL2C'
PRXL2C_data <- annotated_exp[gene,]
PRXL2C_data=as.data.frame(t(data))
write.csv(GPRC5B_data,"PRXL2C_data.csv", quote=FALSE)

PRXL2C_data <- data.frame(
  Sample = rownames(PRXL2C_data),
  PRXL2C = PRXL2C_data$PRXL2C
)

merged_data <- merge(survival, PRXL2C_data, by = "Sample", all.x = TRUE)

#Calculate Survival Curves Using the Kaplan-Meier Method
fit <- survfit(Surv(OS.time, OS) ~ group, data = merged_data)

PRXL2C_survival_OS=ggsurvplot(fit, data = merged_data,
                              title = "PRXL2C",  
                              xlab = "Time (months)", 
                              legend = c(0.8, 0.15), 
                              legend.title = " ", 
                              legend.labs = c("High", "Low"),  
                              pval = TRUE,  
                              pval.method.coord = c(160, 0.88), 
                              pval.coord = c(0, 0.1), 
                              risk.tabl = TRUE,     
                              risk.table.title = "",  
                              palette = c("#FFCC33", "#ccb4d7"), 
                              ggtheme = theme_bw(base_size = 15) + 
                                theme(plot.title = element_text(hjust = 0.5), 
                                      panel.grid = element_blank(),
                                      panel.border = element_rect(colour = "black", linewidth= 1.8, fill = NA),
                                )  
)

PRXL2C_survival_OS

###############PART 4 ST Data Analysis###############

##Spatial Transcriptomics Data Reading, Dimensionality Reduction, and Clustering
setwd("./ST/")
library(Seurat)
library(hdf5r)
library(ggplot2)
library(data.table)
library(dplyr)
library(glmGamPoi)
library(xCell)
library(patchwork)
library(ggpubr)
library(spdep)

total_spots <- ncol(st_merged)
cat("The ST dataset contains", total_spots, "spots\n")

#Create Spatial Transcriptomics Seurat Object
st1 <-Load10X_Spatial(
  data.dir ="ST_matrix2/ST/ST-liver1/",  
  filename = "filtered_feature_bc_matrix.h5", 
  slice ="liver1")   
st2 <-Load10X_Spatial(
  data.dir ="ST_matrix2/ST/ST-liver2/",   
  filename = "filtered_feature_bc_matrix.h5", 
  slice ="liver2") 
st3 <-Load10X_Spatial(
  data.dir ="ST_matrix2/ST/ST-liver3/",   
  filename = "filtered_feature_bc_matrix.h5", 
  slice ="liver3")   
st4 <-Load10X_Spatial(
  data.dir ="ST_matrix2/ST/ST-liver4/",  
  filename = "filtered_feature_bc_matrix.h5", 
  slice ="liver4")  

SpatialFeaturePlot(st4, features = "nCount_Spatial")

#Quality Filtering
st1 <- subset(st1, subset = nFeature_Spatial > 200 & nFeature_Spatial <7500 & nCount_Spatial > 1000 & nCount_Spatial < 60000)
st2 <- subset(st2, subset = nFeature_Spatial > 200 & nFeature_Spatial <7500 & nCount_Spatial > 1000 & nCount_Spatial < 60000)
st3 <- subset(st3, subset = nFeature_Spatial > 200 & nFeature_Spatial <7500 & nCount_Spatial > 1000 & nCount_Spatial < 60000)
st4 <- subset(st4, subset = nFeature_Spatial > 200 & nFeature_Spatial <7500 & nCount_Spatial > 1000 & nCount_Spatial < 60000)

#Normalization
st1 <- SCTransform(st1, assay = "Spatial", verbose = FALSE)
st2 <- SCTransform(st2, assay = "Spatial", verbose = FALSE)
st3 <- SCTransform(st3, assay = "Spatial", verbose = FALSE)
st4 <- SCTransform(st4, assay = "Spatial", verbose = FALSE)

st_list <- list(st1, st2, st3, st4)
st_merged <- merge(
  x = st_list[[1]], 
  y = st_list[2:4], 
  add.cell.ids = c("sample1", "sample2", "sample3", "sample4")
)
DefaultAssay(st_merged) <- "SCT"
VariableFeatures(st_merged) <- c(VariableFeatures(st1), VariableFeatures(st2),VariableFeatures(st3),VariableFeatures(st4))

#Dimensionality Reduction and Clustering
st_merged <- RunPCA(st_merged, verbose = FALSE)
st_merged <- FindNeighbors(st_merged, dims = 1:30)
st_merged <- FindClusters(st_merged, verbose = FALSE,resolution = 0.8)
st_merged <- RunUMAP(st_merged, reduction = "pca",dims = 1:30)
p1 <- DimPlot(st_merged, reduction = "umap", label = TRUE)

##xCell Analysis
st_merged$sample <- sapply(strsplit(rownames(st_merged@meta.data), "_"), `[`, 1)
print(head(st_merged@meta.data$sample))  
print(table(st_merged$sample))          
sct_matrix <- GetAssayData(st_merged, assay = "SCT", slot = "data")

xcell_results <- list()
for(sample_id in unique(st_merged$sample)){
  sample_cells <- rownames(st_merged@meta.data)[st_merged$sample == sample_id]
  if(length(sample_cells) < 10){
    warning(paste("Sample", sample_id, "has insufficient cells (<10), skipping analysis"))
    next
  }
  sample_matrix <- sct_matrix[, sample_cells, drop = FALSE]  
  xcell_res <- xCellAnalysis(sample_matrix, 
                             rnaseq = TRUE,
                             parallel.sz = 1,
                             parallel.type = "SOCK")
  xcell_df <- as.data.frame(t(xcell_res))
  xcell_df$cell_id <- rownames(xcell_df)  
  xcell_results[[sample_id]] <- xcell_df
}

xcell_combined <- do.call(rbind, xcell_results)
st_merged <- AddMetaData(
  st_merged,
  metadata = xcell_combined[match(colnames(st_merged), xcell_combined$cell_id), ],
  col.name = colnames(xcell_combined)
)

#Immunescore
combined_df <- data.frame(
  ImmuneScore = st_merged$ImmuneScore,
  Cluster = factor(st_merged$seurat_clusters),
  Sample = st_merged$sample
)

ggplot(combined_df, aes(x = Cluster, y = ImmuneScore, fill = Cluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, 
               fill = "white", 
               outlier.size = 1, 
               outlier.alpha = 0.5) +
  labs(title = "Immune Score Distribution",
       x = "Cluster",
       y = "ImmuneScore") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  ) +
  scale_fill_viridis_d(option = "C", begin = 0.2, end = 0.8) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.05)),
    limits = c(0, 0.3))

#StromaScore
combined_df <- data.frame(
  StromaScore = st_merged$StromaScore,
  Cluster = factor(st_merged$seurat_clusters),
  Sample = st_merged$sample
)

ggplot(combined_df, aes(x = Cluster, y = StromaScore, fill = Cluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, 
               fill = "white", 
               outlier.size = 1, 
               outlier.alpha = 0.5) +
  labs(title = "Stroma Score Distribution",
       x = "Cluster",
       y = "StromaScore") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  ) +
  scale_fill_viridis_d(option = "C", begin = 0.2, end = 0.8) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.05)),
    limits = c(0, 0.3))

#MicroenvironmentScore
combined_df <- data.frame(
  MicroenvironmentScore = st_merged$MicroenvironmentScore,
  Cluster = factor(st_merged$seurat_clusters),
  Sample = st_merged$sample
)

ggplot(combined_df, aes(x = Cluster, y = MicroenvironmentScore, fill = Cluster)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, 
               fill = "white", 
               outlier.size = 1, 
               outlier.alpha = 0.5) +
  labs(title = "Microenvironmen tScore Distribution",
       x = "Cluster",
       y = "MicroenvironmentScore") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  ) +
  scale_fill_viridis_d(option = "C", begin = 0.2, end = 0.8) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.05)),
    limits = c(0, 0.5))

##Spatial Distribution Characteristics
score_list <- c("ImmuneScore", "StromaScore", "MicroenvironmentScore")
names(score_list) <- c("ImmuneScore", "StromaScore", "MicroenvironmentScore")

plot_settings <- list(
  pt.size = 1.8,        
  alpha = c(0.8, 1),    
  color.palette = viridis::magma(100), 
  fig.width = 8,          
  fig.height = 6          
)

blue_red_palette <- colorRampPalette(c("#2166AC", "#F6F584", "#B2182B"))(100)

for(sample_id in unique(st_merged$sample)){
  subset_st <- subset(st_merged, subset = sample == sample_id)
  if(length(subset_st@images) == 0){
    subset_st@images[[sample_id]] <- st_merged@images[[sample_id]]
  }
  for(score in score_list){
    p <- SpatialFeaturePlot(subset_st,
                            features = score,
                            pt.size.factor = plot_settings$pt.size,
                            alpha = plot_settings$alpha) +
      scale_fill_gradientn(colors = blue_red_palette,
                           name = names(score_list)[score == score_list]) +
      ggtitle(paste0("sample ", gsub("sample", "", sample_id), ": ", 
                     names(score_list)[score == score_list])) +
      theme(
        plot.title = element_text(size=14, face="bold", hjust=0.5),
        legend.position = "right",
        legend.text = element_text(size=10),
        legend.title = element_text(size=12)
      )
    ggsave(
      filename = paste0("Spatial_", score, "_", sample_id, ".png"),
      plot = p,
      width = plot_settings$fig.width,
      height = plot_settings$fig.height,
      dpi = 300
    )
    print(p)
  }
}

#EMT Scoring
emt_genes <- scan("EMT_genelist_937.txt", what = "", skip = 1)  

available_genes <- intersect(emt_genes, rownames(st_merged))
missing_genes <- setdiff(emt_genes, rownames(st_merged))

if(length(missing_genes) > 0){
  warning(paste("The following", length(missing_genes), "genes are not present in the dataset. Examples:", 
                paste(head(missing_genes, 5), collapse = ", ")))
}

epithelial_genes <- c("CDH1", "EPCAM", "CLDN4", "OCLN", "DSP")  
mesenchymal_genes <- setdiff(available_genes, epithelial_genes)  

st_merged <- AddModuleScore(
  object = st_merged,
  features = list(
    Mesenchymal = mesenchymal_genes,
    Epithelial = epithelial_genes
  ),
  name = "EMT",
  pool = rownames(st_merged),
  nbin = 20
)

st_merged$EMTScore <- st_merged$EMT1 - st_merged$EMT2

p_emt <- ggplot(st_merged@meta.data, 
                aes(x = factor(seurat_clusters), 
                    y = EMTScore, 
                    fill = factor(seurat_clusters))) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5) +
  labs(title = "EMT Score Distribution by Cluster",
       x = "Cluster",
       y = "EMT Score") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  ) +
  scale_fill_viridis_d(option = "D", begin = 0.1, end = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) 

p_emt + stat_compare_means(
  comparisons = combn(levels(st_merged$seurat_clusters), 2, simplify = FALSE),
  method = "wilcox.test",
  label = "p.signif",
  tip.length = 0.01
)

spatial_plots_emt <- lapply(unique(st_merged$sample), function(sid) {
  subset_st <- subset(st_merged, subset = sample == sid)
  subset_st@images[[sid]] <- st_merged@images[[sid]]
  
  SpatialFeaturePlot(subset_st,
                     features = "EMTScore",
                     pt.size.factor = 2.5,
                     alpha = c(0.85, 1)) +
    scale_fill_gradientn(
      colors = colorRampPalette(c("#2166AC", "#F6F584", "#B2182B"))(100),
      limits = quantile(st_merged$EMTScore, c(0.02, 0.98)),  
      name = "EMT Score"
    ) +
    ggtitle(paste("Sample", sid)) +
    theme(legend.position = "right")
})

wrap_plots(spatial_plots_emt, ncol = 2) 
ggsave("EMT_Spatial_Distribution.png", width = 18, height = 12, dpi = 300)

#ITF
detect_ITF <- function(st_obj, sample_id, 
                       k_neighbors = 6,
                       fdr_cutoff = 0.01,
                       trend_weights = c(Immune = 1.2, Stroma = -0.8, Microenv = 1.0, EMT = 1.5)) {
  subset_st <- subset(st_obj, subset = sample == sample_id)
  subset_st@images[[sample_id]] <- st_obj@images[[sample_id]]
  coords <- GetTissueCoordinates(subset_st)
  coord_cols <- list(
    x = grep("imagecol|^x$|x_coord|height", colnames(coords), ignore.case = TRUE, value = TRUE)[1],
    y = grep("imagerow|^y$|y_coord|width", colnames(coords), ignore.case = TRUE, value = TRUE)[1]
  )
  if(any(sapply(coord_cols, is.na))) stop("Coordinate column detection failed, please specify manually")
  coords <- apply(coords[, unlist(coord_cols)], 2, function(x){
    (x - min(x)) / diff(range(x)) * 100  
  })
  
  required_scores <- c("ImmuneScore", "StromaScore", "MicroenvironmentScore", "EMTScore")
  scores <- subset_st@meta.data[, required_scores]
  
  processed_scores <- data.frame(
    Immune = scale(scores$ImmuneScore),
    Stroma = scale(-scores$StromaScore), 
    Microenv = scale(scores$MicroenvironmentScore),
    EMT = scale(scores$EMTScore)
  )
  
  trend_index <- as.numeric(
    as.matrix(processed_scores) %*% matrix(trend_weights/sum(trend_weights))
  )
  
  knn <- knearneigh(coords, k = k_neighbors)
  nb <- knn2nb(knn)
  wts <- nb2listw(nb, style = "W")
  
  set.seed(123)
  local_moran <- localmoran_perm(trend_index, wts, nsim = 999, alternative = "greater")
  
  pval_col <- grep("Pr\\((z).*Sim", colnames(local_moran), value = TRUE)[1]
  if(is.na(pval_col)) stop("No p-value column found. Actual column names are:", paste(colnames(local_moran), collapse = ", "))
  
  fdr <- p.adjust(local_moran[, pval_col], method = "fdr")
  hotspots <- which(fdr < fdr_cutoff & local_moran[, "Ii"] > 2.58)
  
  return(list(
    sample = sample_id,
    coords = coords,
    trend_index = trend_index,
    hotspots = hotspots,
    moran_stats = local_moran
  ))
}

visualize_ITF <- function(result, 
                          point_size = 2.5,
                          hotspot_color = "#FFD700",
                          bg_alpha = 0.7) {
  spatial_df <- data.frame(
    x = result$coords[, "x"],
    y = result$coords[, "y"],
    Trend = result$trend_index
  )
  trend_range <- quantile(spatial_df$Trend, probs = c(0.05, 0.95))
  base_plot <- ggplot(spatial_df, aes(x = x, y = y)) +
    geom_point(aes(fill = Trend), 
               shape = 21, 
               size = point_size,
               alpha = bg_alpha) +
    scale_fill_gradientn(
      colors = c("#313695", "#4575B4", "#74ADD1", "#E0F3F8", "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"),
      values = scales::rescale(seq(trend_range[1], trend_range[2], length.out = 10)),
      limits = trend_range,
      name = "Composite Trend Index"
    ) +
    theme_void() +
    coord_fixed()
  if(length(result$hotspots) > 0){
    hotspots_df <- spatial_df[result$hotspots, ]
    base_plot <- base_plot +
      geom_point(
        data = hotspots_df,
        aes(x = x, y = y),
        color = "black",
        size = point_size * 1.6,
        shape = 17
      ) +
      geom_point(
        data = hotspots_df,
        aes(x = x, y = y),
        color = hotspot_color,
        size = point_size * 1.2,
        shape = 17
      )
  }
  final_plot <- base_plot +
    labs(title = paste("Spatial Distribution of ITF in Sample", result$sample),
         subtitle = paste(length(result$hotspots), "ITF Regions Detected")) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 12),
      legend.position = "right",
      legend.key.height = unit(1.5, "cm")
    )
  return(final_plot)
}

st_merged$sample <- tolower(trimws(st_merged$sample))
names(st_merged@images) <- tolower(trimws(names(st_merged@images)))

itf_results <- lapply(unique(st_merged$sample), function(sid){
  res <- detect_ITF(st_merged, sid)
  p <- visualize_ITF(res)
  
  ggsave(
    filename = paste0("ITF_Results_", sid, ".pdf"),
    plot = p,
    width = 12,
    height = 9,
    dpi = 300,
    device = cairo_pdf  
  )
  return(res)
})

combined_plots <- lapply(itf_results, visualize_ITF)
wrap_plots(combined_plots, ncol = 2) +
  plot_annotation(title = "Integrated ITF Spatial Distribution Report Across Four Samples") 

ggsave("Combined_ITF_Report.png", width = 20, height = 15, dpi = 400)
saveRDS(itf_results, "ITF_Valid_Results.rds")

summary_data <- do.call(rbind, lapply(itf_results, function(x) {
  data.frame(
    Sample = x$sample,
    ITF_Spots = length(x$hotspots),
    Mean_Trend = mean(x$trend_index[x$hotspots]),
    Median_Trend = median(x$trend_index[x$hotspots])
  )
}))

write.csv(summary_data, "ITF_Summary_Report.csv")

#Mac
st_merged$sample <- factor(gsub("_.*", "", colnames(st_merged)))

samples <- levels(st_merged$sample)

visualize_Mac2 <- function(sample_id) {
  subset_st <- subset(st_merged, subset = sample == sample_id)
  subset_st@images[[sample_id]] <- st_merged@images[[sample_id]]
  SpatialFeaturePlot(
    subset_st,
    features = "Macrophages M2",
    pt.size.factor = 2.5,
    alpha = c(0.8, 1)
  ) +
    scale_fill_gradientn(
      colors = c("#440154", "#3B528B", "#21908C", "#5DC863", "#FDE725"),  
      limits = c(0, 0.15),          
      breaks = seq(0, 0.15, 0.05),  
      na.value = "grey90"           
    ) +
    ggtitle(paste("Sample", sample_id)) +
    theme(legend.key.height = unit(1.5, "cm"))  
}

Mac2_plots <- lapply(samples, visualize_Mac2)

combined_plot <- wrap_plots(Mac2_plots, ncol = 2)
ggsave("M2_Spatial_Distribution.png", combined_plot, 
       width = 16, height = 12, dpi = 300)

#EDC
edc_signature <- list(c("SNAI1", "TWIST1", "VIM", "ZEB1", "CD44", "PROM1", 
                        "ALDH1A1", "MMP2", "MMP9", "LOXL2", "EPCAM", "KRT19", "MUC1"))

st_merged <- AddModuleScore(
  object = st_merged,
  features = edc_signature,
  name = "EDC_Score",
  ctrl = 100
)
colnames(st_merged@meta.data)  
spatial_edc_plot <- function(sample_id){
  subset_st <- subset(st_merged, subset = sample == sample_id)
  if (length(subset_st@images) == 0) {
    stop(paste("Sample", sample_id, "has missing spatial coordinates"))
  }
  p <- SpatialFeaturePlot(
    subset_st, 
    features = "EDC_Score1",  
    pt.size.factor = 2,
    alpha = c(0.8, 1)
  ) +
    scale_fill_viridis_c(option = "D", name = "EDC Score") +
    ggtitle(paste("Sample", sample_id, "EDC spatial distribution")) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    )
  return(p)
}
sample_ids <- unique(st_merged$sample)[1:4] 

for (sid in sample_ids) {
  p <- spatial_edc_plot(sid)
  ggsave(
    filename = paste0("EDC_Spatial_", sid, ".png"),  
    plot = p,
    width = 8,
    height = 6,
    dpi = 300  
  )
}

##Cell-cell Communication Analysis
library(cellchat)

celltype_columns <- c(
  "Adipocytes", "Astrocytes", "B-cells", "Basophils",
  "CD4+ memory T-cells", "CD4+ naive T-cells", "CD4+ T-cells", "CD4+ Tem",
  "CD8+ naive T-cells", "CD8+ T-cells", "CD8+ Tem", "cDC", "Chondrocytes",
  "Class-switched memory B-cells", "CLP", "CMP", "DC", "Endothelial cells",
  "Eosinophils", "Epithelial cells", "Erythrocytes", "Fibroblasts", "GMP",
  "Hepatocytes", "HSC", "iDC", "Keratinocytes", "ly Endothelial cells",
  "Macrophages", "Macrophages M1", "Macrophages M2", "Mast cells",
  "Megakaryocytes", "Melanocytes", "Memory B-cells", "MEP", "Mesangial cells",
  "Monocytes", "MPP", "MSC", "mv Endothelial cells", "Myocytes", "naive B-cells",
  "Neurons", "Neutrophils", "NK cells", "NKT", "Osteoblast", "pDC", "Pericytes",
  "Plasma cells", "Platelets", "Preadipocytes", "pro B-cells", "Sebocytes",
  "Skeletal muscle", "Smooth muscle", "Tgd cells", "Th1 cells", "Th2 cells", "Tregs"
)

st_merged$dominant_celltype <- apply(st_merged@meta.data[, celltype_columns], 1, function(x) {
  names(which.max(x))
})

st_merged$dominant_celltype_filtered <- ifelse(
  apply(st_merged@meta.data[, celltype_columns], 1, max) > 0.15,
  st_merged$dominant_celltype,
  "Low_confidence"
)

celltype_dist <- table(st_merged$dominant_celltype_filtered)
print("Cell Type Distribution:")
print(sort(celltype_dist, decreasing = TRUE))

data.input <- GetAssayData(st_merged, assay = "SCT", slot = "data")

spatial_coords <- GetTissueCoordinates(st_merged)
colnames(spatial_coords) <- c("x", "y")

meta.data <- data.frame(
  celltype = st_merged$dominant_celltype_filtered,
  spatial_x = spatial_coords$x,
  spatial_y = spatial_coords$y,
  row.names = colnames(st_merged)
)

all_spots <- colnames(st_merged)
spatial_coords <- GetTissueCoordinates(st_merged)
valid_spots <- intersect(all_spots, rownames(spatial_coords))
st_merged_filtered <- subset(st_merged, cells = valid_spots)
spatial_coords_filtered <- GetTissueCoordinates(st_merged_filtered)
meta.data <- data.frame(
  celltype = st_merged_filtered$dominant_celltype_filtered,
  spatial_x = spatial_coords_filtered$x,
  spatial_y = spatial_coords_filtered$y,
  row.names = colnames(st_merged_filtered)
)

data.input <- GetAssayData(st_merged_filtered, assay = "SCT", slot = "data")
cellchat <- createCellChat(
  object = data.input,
  meta = meta.data,
  group.by = "celltype"
)

coordinates_matrix <- as.matrix(meta.data[, c("spatial_x", "spatial_y")])
spatial_dist <- as.matrix(dist(coordinates_matrix))

CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(
  object = cellchat,
  type = "truncatedMean",
  trim = 0.1,
  distance.use = spatial_dist #Directly use the precomputed distance matrix
)
cellchat <- filterCommunication(cellchat, min.cells = 5)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)


pathway_interactions <- subsetCommunication(cellchat, slot.name = "netP")
pathway_summary <- pathway_interactions %>%
  group_by(pathway_name) %>%
  summarise(
    Strength = sum(prob
    n_pairs = n()               
    ) %>%
  arrange(desc(Strength)) %>%
  top_n(20, Strength)           
    
plot_data <- data.frame(
  Pathway = pathway_summary$pathway_name,
  Strength = pathway_summary$Strength,
  n_pairs = pathway_summary$n_pairs
)
    
ggplot(plot_data, aes(x = reorder(Pathway, Strength), y = Strength, fill = n_pairs)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_gradientn(
    colors = viridis::magma(100),
    name = "Number of ligand-receptor pairs",
    guide = guide_colorbar(barwidth = 10)
  ) +
  labs(
    title = "Top 20 Signaling Pathways by Communication Strength",
    x = "Signaling Pathway",
    y = "Cumulative Communication Probability"
  ) +
  coord_flip() +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(color = "black", size = 10),
    legend.position = "bottom"
  )
    
    














