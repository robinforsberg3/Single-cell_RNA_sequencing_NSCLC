## libraries ##
library(Seurat)

## download data ##
nsclc_sm <- Read10X_h5(filename = '20k_NSCLC_DTC_3p_nextgem_Multiplex_count_raw_feature_bc_matrix.h5')
str(nsclc_sm)
cts <- nsclc_sm$`Gene Expression`

## Seurat object ##
nsclc_seu <- CreateSeuratObject(counts=cts, project='HIDC', min.cells=3, min.features=200)

## QC ##
nsclc_seu[['percentage_mt']] <- PercentageFeatureSet(nsclc_seu, pattern='^MT-')
View(nsclc_seu@meta.data)

VlnPlot(nsclc_seu, features = c("nCount_RNA", "nFeature_RNA", "percentage_mt"), ncol = 3)

FeatureScatter(nsclc_seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +
  geom_smooth(method = 'lm')

nsclc_seu <- subset(nsclc_seu, subset= nFeature_RNA > 250 & nFeature_RNA < 3000 & percentage_mt < 10)

## Normalisation ##
nsclc_seu <- NormalizeData(nsclc_seu)
str(nsclc_seu)

## Highly variable genes ## 
nsclc_seu <- FindVariableFeatures(nsclc_seu, selection.method='vst', nfeatures=2000)

top10 <- head(VariableFeatures(nsclc_seu), 10)
top10_plot <- VariableFeaturePlot(nsclc_seu)
LabelPoints(plot = top10_plot, points = top10, repel = TRUE)

## scaling ##
all_genes <- rownames(nsclc_seu)
nsclc_seu <- ScaleData(nsclc_seu, features = all_genes)
View(nsclc_seu@assays$RNA)

## PCA ##
nsclc_seu <- RunPCA(nsclc_seu, features = VariableFeatures(nsclc_seu))
DimPlot(nsclc_seu, reduction = "pca") + NoLegend()
ElbowPlot(nsclc_seu)

## Clustering ##
nsclc_seu <- FindNeighbors(nsclc_seu, dims = 1:15)
nsclc_seu <- FindClusters(nsclc_seu, resolution = c(0.1, 0.3, 0.5, 0.7, 1))
View(nsclc_seu@meta.data)
DimPlot(nsclc_seu, group.by = 'RNA_snn_res.0.1', label = TRUE)
Idents(nsclc_seu) <- 'RNA_snn_res.0.1' # set identity of clusters

## UMAP ## 
nsclc_seu <- RunUMAP(nsclc_seu, dims = 1:15)
DimPlot(nsclc_seu, reduction = 'umap')




