#setup1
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

HSCA_extended <- readRDS("E:/scRNA-seq/Liver_Aging/R_inwin/sweatgland/HSCA_extended.rds")
Idents(HSCA_extended)<-HSCA_extended$inherited_celltype_lvl_2
sg<-subset(HSCA_extended,ident=c("Eccrine sweat Gland"))
rm(HSCA_extended)


meta <- sg@meta.data %>%
  rownames_to_column(var = "cell_id") %>%
  mutate(
    subject_key = str_extract(subject_ID, "GSE\\d+_S\\d+"),
    age_years = na_if(as.character(age_years), ""),
    age_years = na_if(age_years, "unknown"),
    age_years = na_if(age_years, "NA")
  )

subject_age_map <- tribble(
  ~subject_key,     ~age_fill,
  "GSE274955_S1",   23,
  "GSE274955_S2",   53,
  "GSE274955_S3",   85
)

meta_filled <- meta %>%
  left_join(subject_age_map, by = "subject_key") %>%
  mutate(
    age_years = if_else(
      is.na(age_years),
      age_fill,
      as.numeric(age_years)
    )
  ) %>%
  select(-age_fill) %>%
  column_to_rownames(var = "cell_id")

sg@meta.data <- meta_filled