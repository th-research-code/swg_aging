#step2
library(Matrix)
library(Seurat)
library(ggplot2)
library(viridis)
library(SeuratData)
library(patchwork)
library(dplyr)
library(SeuratExtendData)
library(SeuratExtend)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(tidyverse)
library(tibble)
library(scDblFinder)

counts <- Read10X_h5("GSM6910166_ESG1_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
seurat_ESG1 <- CreateSeuratObject(counts, project="seurat_ESG1")
counts <- Read10X_h5("GSM6910167_ESG2_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
seurat_ESG2 <- CreateSeuratObject(counts, project="seurat_ESG2")
counts <- Read10X_h5("GSM6910168_ESG3_filtered_feature_bc_matrix.h5", use.names = TRUE, unique.features = TRUE)
seurat_ESG3 <- CreateSeuratObject(counts, project="seurat_ESG3")

#Normalize
seurat_ESG1 <- NormalizeData(seurat_ESG1) %>% FindVariableFeatures(nfeatures = 3000)
seurat_ESG2 <- NormalizeData(seurat_ESG2) %>% FindVariableFeatures(nfeatures = 3000)
seurat_ESG3 <- NormalizeData(seurat_ESG3) %>% FindVariableFeatures(nfeatures = 3000)

sg2 <-
  merge(x = seurat_ESG1,
        y = list(
          seurat_ESG2,seurat_ESG3),
        add.cell.ids =
          c("GSM6910166", "GSM6910167", "GSM6910168"),
        project = "sgku")

sg2 <- NormalizeData(sg2)
sg2 <- FindVariableFeatures(sg2)

sg2 <- ScaleData(sg2)
sg2 <- RunPCA(sg2)
sg2 <- FindNeighbors(sg2, dims = 1:30, reduction = "pca")
sg2 <- FindClusters(sg2, resolution = 0.5, cluster.name = "unintegrated_clusters")
sg2 <- RunUMAP(sg2, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")

sg2 <- IntegrateLayers(object = sg2, method = CCAIntegration, orig.reduction ="pca", new.reduction = "integrated.cca", verbose = FALSE )

sg2[["RNA"]] <- JoinLayers(sg2[["RNA"]])

sg2[["percent.mt"]] <- PercentageFeatureSet(sg2, pattern = "^MT[-\\.]")
VlnPlot(sg2, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

sg2 <- subset(sg2, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & percent.mt > 0)

sg2 <- FindNeighbors(sg2, reduction = "integrated.cca", dims = 1:30)
sg2 <- FindClusters(sg2, resolution = 0.2)
sg2 <- RunUMAP(sg2, dims = 1:30, reduction = "integrated.cca")
DimPlot(sg2, reduction = "umap", label = TRUE)

#annotation
#Markers
Cluster.markers <- FindAllMarkers(sg2, only.pos = TRUE)
Cluster.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 2, p_val < 0.01)


#unique Genes Heatmap
Cluster.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 0.5, p_val < 0.01) %>%
  slice_head(n = 10) %>%
  ungroup() -> top10
DoHeatmap(sg2, features = top10$gene, size = 3)

FeaturePlot(sg2,reduction = "umap",features = c("COL1A1","S100A7","S100P","KRT77"))
FeaturePlot(sg2,reduction = "umap",features = c("PTPRC","KRT1","VIM","PECAM1"))
FeaturePlot(sg2,reduction = "umap",features = c("KRT17","S100A2","S100P","KRT77"))
FeaturePlot(sg2,reduction = "umap",features = c("AQP5","KRT18","KRT8","DCD"))
FeaturePlot(sg2,reduction = "umap",features = c("ACTA2","KRT5","KRT14","ACTG2"))
FeaturePlot(sg2,reduction = "umap",features = c("KRT6A","KRT16","SLC2A1","S100A2"))
FeaturePlot(sg2,reduction = "umap",features = c("DCT","TYR","RGS5","PDGFRB"))

new_ident <- setNames(
  c(
    "ESG_Duct_basal_cells",       # 0
    "Fibroblast",                 # 1
    "ESG_Duct_luminal_cells",     # 2
    "ESG_Duct_luminal_cells",     # 3
    "Lymphocytes",                # 4
    "ESG_Duct_basal_cells",       # 5
    "Endothelial",                # 6
    "ESG_Secretory_luminal_cells",# 7
    "Pericytes",                  # 8
    "ESG_Secretory_luminal_cells",# 9
    "SmoothMuscleCells",          # 10
    "ESG_Myoepithelial_cells",    # 11
    "Melanocytes",                # 12
    "Schwann_cells",              # 13
    "Unknown"                     # 14
  ),
  levels(sg2)
)

sg2 <- RenameIdents(sg2, new_ident)
sg2$annotation1 <- Idents(sg2)

sg2<-subset(sg2,idents=c("ESG_Duct_basal_cells","ESG_Duct_luminal_cells",
                        "ESG_Secretory_luminal_cells","ESG_Myoepithelial_cells"))

sg2 <- FindNeighbors(sg2, reduction = "integrated.cca", dims = 1:30)
sg2 <- FindClusters(sg2, resolution = 0.2)
sg2 <- RunUMAP(sg2, dims = 1:30, reduction = "integrated.cca")

FeaturePlot(sg2,reduction = "umap",features = c("AQP5","KRT8","KRT18","DCD"))
FeaturePlot(sg2,reduction = "umap",features = c("KRT6A","KRT1","S100P","S100A2"))

new_ident <- setNames(
  c(
    "ESG_Duct_luminal_cells",       # 0
    "Keratincyte",       # 1
    "Keratincyte",     # 2
    "ESG_Duct_basal_cells",     # 3
    "ESG_Secretory_Dark_cells",   # 4
    "ESG_Duct_basal_cells",       # 5
    "ESG_Secretory_Clear_cells",  # 6
    "ESG_Myoepithelial_cells"    # 7
  ),
  levels(sg2)
)

sg2 <- RenameIdents(sg2, new_ident)
sg2$annotation2 <- Idents(sg2)

sg2<-subset(sg2,idents=c("ESG_Duct_basal_cells","ESG_Duct_luminal_cells",
                         "ESG_Secretory_Dark_cells","ESG_Secretory_Clear_cells",
                         "ESG_Myoepithelial_cells"))

sg2 <- FindNeighbors(sg2, reduction = "integrated.cca", dims = 1:30)
sg2 <- FindClusters(sg2, resolution = 0.2)
sg2 <- RunUMAP(sg2, dims = 1:30, reduction = "integrated.cca")


#Doublet elimination
sce <- as.SingleCellExperiment(sg2,assay = "RNA")
set.seed(123)
sce <- scDblFinder(
  sce,
  samples = "orig.ident",
  multiSampleMode = "split",
  BPPARAM = BiocParallel::MulticoreParam(3)
)

table(sce$orig.ident, sce$scDblFinder.class)

dbl_class <- setNames(
  sce$scDblFinder.class,
  colnames(sce)
)

dbl_score <- setNames(
  sce$scDblFinder.score,
  colnames(sce)
)

sg2$scDblFinder.class <-
  dbl_class[colnames(sg2)]

sg2$scDblFinder.score <-
  dbl_score[colnames(sg2)]

sg2 <- subset(
  sg2,
  subset = scDblFinder.class == "singlet"
)

#S100P(-) annotation
Idents(sg2)<-sg2$annotation2
ductl<-subset(sg2,idents="ESG_Duct_luminal_cells")
ductl <- FindNeighbors(ductl, reduction = "integrated.cca", dims = 1:30)
ductl <- FindClusters(ductl, resolution = 0.3)
ductl <- RunUMAP(ductl, dims = 1:30, reduction = "integrated.cca")


new_ident <- setNames(
  c(
    "ESG_S100P-_Duct_luminal_cells",       # 0
    "ESG_S100P-_Duct_luminal_cells",       # 1
    "ESG_S100P-_Duct_luminal_cells",     # 2
    "ESG_S100P+_Duct_luminal_cells"     # 3
  ),
  levels(ductl)
)

ductl <- RenameIdents(ductl, new_ident)
ductl$annotation3 <- Idents(ductl)

#sg2 return
annotation3_final <- setNames(
  as.character(sg2$annotation2),
  colnames(sg2)
)

sub_annotation3 <- setNames(
  as.character(ductl$annotation3),
  colnames(ductl)
)

common_cells <- intersect(
  colnames(sg2),
  colnames(ductl)
)

valid_cells <- common_cells[
  !is.na(sub_annotation3[common_cells]) &
    trimws(sub_annotation3[common_cells]) != "" &
    sub_annotation3[common_cells] != "NA"
]

annotation3_final[valid_cells] <-
  sub_annotation3[valid_cells]

sg2$annotation3 <-
  annotation3_final[colnames(sg2)]

saveRDS(sg2,file = "2.3.kyotouData_sg_addCelltype.RDS")
