library(scDblFinder)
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


#AddMetaData
sg2@meta.data$age_years <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ 68,
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ 74,
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ 83,
  TRUE ~ NA_real_
)
sg2@meta.data$sex <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Female",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Male",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Female",
  TRUE ~ NA_character_
)
sg2@meta.data$Dataset <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Duerna_Tie_2024",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Duerna_Tie_2024",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Duerna_Tie_2024",
  TRUE ~ NA_character_
)
sg2@meta.data$anatomical_region_level1 <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Trunk",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Trunk",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Head",
  TRUE ~ NA_character_
)
sg2@meta.data$anatomical_region_level2 <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Trunk",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Trunk",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Face",
  TRUE ~ NA_character_
)
sg2@meta.data$inherited_celltype_lvl_2 <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Eccrine sweat Gland",
  TRUE ~ NA_character_
)
sg2@meta.data$inherited_celltype_lvl_2 <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Eccrine sweat Gland",
  TRUE ~ NA_character_
)
sg2@meta.data$celltype_lvl_2 <- dplyr::case_when(
  sg2@meta.data$orig.ident == "seurat_ESG1" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG2" ~ "Eccrine sweat Gland",
  sg2@meta.data$orig.ident == "seurat_ESG3" ~ "Eccrine sweat Gland",
  TRUE ~ NA_character_
)



sg2@meta.data$inherited_celltype_lvl_4 <- dplyr::case_when(
  sg2@meta.data$annotation3 == "ESG_Myoepithelial_cells" ~ "Myoepithelial",
  sg2@meta.data$annotation3 == "ESG_Secretory_Clear_cells" ~ "Clear cell 1",
  sg2@meta.data$annotation3 == "ESG_Secretory_Dark_cells" ~ "Dark cell",
  sg2@meta.data$annotation3 == "ESG_S100P+_Duct_luminal_cells" ~ "S100P+ luminal",
  sg2@meta.data$annotation3 == "Keratino_Duct_luminal_cells" ~ "Keratino_Duct_luminal",
  sg2@meta.data$annotation3 == "ESG_Duct_basal_cells" ~ "Basal luminal",
  TRUE ~ NA_character_
)

sg2@meta.data$celltype_lvl_4 <- dplyr::case_when(
  sg2@meta.data$annotation3 == "ESG_Myoepithelial_cells" ~ "Myoepithelial",
  sg2@meta.data$annotation3 == "ESG_Secretory_Clear_cells" ~ "Clear cell 1",
  sg2@meta.data$annotation3 == "ESG_Secretory_Dark_cells" ~ "Dark cell",
  sg2@meta.data$annotation3 == "ESG_S100P+_Duct_luminal_cells" ~ "S100P+ luminal",
  sg2@meta.data$annotation3 == "Keratino_Duct_luminal_cells" ~ "Keratino_Duct_luminal",
  sg2@meta.data$annotation3 == "ESG_Duct_basal_cells" ~ "Basal luminal",
  TRUE ~ NA_character_
)

#merge

sg_merge<- 
  merge(x = sg, 
        y = list(
          sg2), 
        add.cell.ids = 
          c("atl", "ku"), 
        project = "sg_merge")
sg_merge <- NormalizeData(sg_merge)
sg_merge<- FindVariableFeatures(sg_merge)
sg_merge <- ScaleData(sg_merge, features = rownames(sg_merge))
sg_merge <- RunPCA(sg_merge)
sg_merge <- FindNeighbors(sg_merge, dims = 1:30, reduction = "pca")
sg_merge <- FindClusters(sg_merge, resolution = 0.5, cluster.name = "unintegrated_clusters")
sg_merge <- RunUMAP(sg_merge, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")

saveRDS(sg_merge,file = "3.sg_merge_preInt.RDS")

#Add_mt_percent
sg_merge[["percent.mt"]] <- PercentageFeatureSet(sg_merge, pattern = "^MT[-\\.]")
VlnPlot(sg_merge, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

sg_merge$sample <- as.character(sg_merge$sample)

idx <- is.na(sg_merge$sample)

sg_merge$sample[idx] <- as.character(
  sg_merge$orig.ident[idx]
)



#remove No age dataset
Dataset_meta <- sg_merge@meta.data[
  is.na(sg_merge@meta.data$age_years),
]

Dataset_meta

Idents(sg_merge)<-sg_merge$Dataset

sg_merge<-subset(sg_merge,idents=c("Kim_Nagao_2020_three_prime", "Dunlap_Rao_2022","He_Yassky_2020",
"Takahashi_Lowry_2019","He_Guo_2020", "Cheng_Cho_2018_1", "Wang_Xie_2025"),invert=TRUE)



wsg <- IntegrateLayers(object = sg_merge, method = CCAIntegration, orig.reduction ="pca", new.reduction = "integrated.cca", verbose = FALSE )

wsg[["RNA"]] <- JoinLayers(wsg[["RNA"]])

wsg <- FindNeighbors(wsg, reduction = "integrated.cca", dims = 1:30)
wsg <- FindClusters(wsg, resolution = 0.2)
wsg <- RunUMAP(wsg, dims = 1:30, reduction = "integrated.cca")

#QC
DimPlot(wsg,reduction="umap",group.by="celltype_lvl_4")

sg_merge <- subset(sg_merge, subset = nFeature_RNA > 200 &  percent.mt < 25 & percent.mt > 0)


saveRDS(wsg,file = "4.whole_sg_cell.RDS")


wsg@meta.data <- wsg@meta.data %>%
  mutate(
    age_stage = case_when(
      age_years <= 40 ~ "young",
      age_years >= 41 & age_years <= 60 ~ "middle",
      age_years >= 61 & age_years <= 90 ~ "aged",
      TRUE ~ NA_character_
    )
  )
wsg$age_stage <- as.character(wsg$age_stage)

wsg$age_stage[is.na(wsg$age_stage)] <- "Unknown"

wsg$age_stage <- factor(wsg$age_stage, levels = c("young", "middle", "aged", "Unknown"))



#metaData modify
meta <- wsg@meta.data %>%
  rownames_to_column(var = "cell_id") %>%
  mutate(
    subject_key = str_extract(subject_ID, "GSE\\d+_S\\d+"),
    age_range = na_if(as.character(age_range), ""),
    age_range = na_if(age_range, "unknown"),
    age_range = na_if(age_range, "NA")
  )

subject_age_map <- tribble(
  ~subject_key,     ~age_fill,
  "GSE274955_S1",   "13-25",
  "GSE274955_S2",   "41-60",
  "GSE274955_S3",   "61-80"
)

meta_filled <- meta %>%
  left_join(subject_age_map, by = "subject_key") %>%
  mutate(
    age_range = if_else(
      is.na(age_range),
      age_fill,
      age_range
    )
  ) %>%
  select(-age_fill) %>%
  column_to_rownames(var = "cell_id")

wsg@meta.data <- meta_filled

wsg@meta.data$ct.age_st <- paste(wsg@active.ident, wsg@meta.data$age_stage, sep = "_")
wsg@meta.data <- wsg@meta.data %>%
  dplyr::mutate(
    celltype_lvl_4 = gsub("Clear cell 1", "Clear cell", celltype_lvl_4)
  )


wsg@meta.data <- wsg@meta.data %>%
  dplyr::mutate(
    celltype_lvl_4 = gsub("Clear cell 2", "Clear cell", celltype_lvl_4)
  )
Idents(wsg)<-wsg$celltype_lvl_4

wsg@meta.data$ct.age_st <- paste(wsg@active.ident, wsg@meta.data$age_stage, sep = "_")

wsg$sg_celltype <- dplyr::case_when(
  wsg$celltype_lvl_4 %in% c("Myoepithelial", "Clear cell", "Dark cell") ~ "Coil",
  TRUE ~ "Duct"
)



#Keratino_Duct_luminal_cells remove
Idents(wsg)<-wsg$celltype_lvl_4
cells_remove <- WhichCells(wsg, idents = c("Keratino_Duct_luminal"))
wsg <- subset(wsg, cells = setdiff(colnames(wsg), cells_remove))
wsg <- FindNeighbors(wsg, reduction = "integrated.cca", dims = 1:30)
wsg <- FindClusters(wsg, resolution = 0.2)
wsg <- RunUMAP(wsg, dims = 1:10, reduction = "integrated.cca")


wsg$celltype_sg<-wsg$celltype_lvl_4
wsg@meta.data <- wsg@meta.data %>%
dplyr::mutate(
celltype_sg = gsub("Basal luminal", "Duct Basal", celltype_sg)
)

wsg@meta.data <- wsg@meta.data %>%
dplyr::mutate(
celltype_sg = gsub("S100P+ luminal", "Duct luminal", celltype_sg, fixed = TRUE)
)

saveRDS(wsg,file = "5.whole_sg_prefinalQC.RDS")
#QC
VlnPlot(wsg, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, group.by = "celltype_sg")
wsg  <- subset(wsg, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & nCount_RNA < 80000 & percent.mt < 25 & percent.mt > 0)
#checkcluster

wsg <- FindNeighbors(wsg, reduction = "integrated.cca", dims = 1:40)
wsg <- FindClusters(wsg, resolution = 0.1)
wsg <- RunUMAP(wsg, dims = 1:40, reduction = "integrated.cca")

DimPlot(wsg,reduction = "umap",group.by = "celltype_sg")+theme(aspect.ratio = 1)

#score1
senmayo<-list(c("ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BEX3","BMP2","BMP6","C3","CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26","CCL3","CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF1","CSF2","CSF2RB","CST4","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16","CXCL2","CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF","EGFR","EREG","ESM1","ETS2","FAS","FGF1","FGF2","FGF7","GDF15","GEM","GMFG","HGF","HMGB1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3","IGFBP4","IGFBP5","IGFBP6","IGFBP7","IL10","IL13","IL15","IL18","IL1A","IL1B","IL2","IL32","IL6","IL6ST","IL7","INHA","IQGAP2","ITGA2","ITPKA","JUN","KITLG","LCP1","MIF","MMP1","MMP10","MMP12","MMP13","MMP14","MMP2","MMP3","MMP9","NAP1L4","NRG1","PAPPA","PECAM1","PGF","PIGF","PLAT","PLAU","PLAUR","PTBP1","PTGER2","PTGES","RPS6KA5","SCAMP4","SELPLG","SEMA3F","SERPINB4","SERPINE1","SERPINE2","SPP1","SPX","TIMP2","TNF","TNFRSF10C","TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2","VEGFA","VEGFC","VGF","WNT16","WNT2"))
wsg <- AddModuleScore(
  object = wsg,
  features = senmayo,
  name = 'senmayo'
)

genes <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = "GO:0072089",
  keytype = "GOALL",
  columns = c("SYMBOL")
)
stempro<-list(genes$SYMBOL)

wsg <- AddModuleScore(
  object = wsg,
  features = stempro,
  name = 'stemscore'
)

unfoldpro<-list(c("ALDH18A1","ARFGAP1","ASNS","ATF3","ATF4","ATF6","ATP6V0D1","BAG3","BANF1","CALR","CCL2","CEBPB","CEBPG","CHAC1","CKS1B","CNOT2","CNOT4","CNOT6","CXXC1","DCP1A","DCP2","DCTN1","DDIT4","DDX10","DKC1","DNAJA4","DNAJB9","DNAJC3","EDC4","EDEM1","EEF2","EIF2AK3","EIF2S1","EIF4A1","EIF4A2","EIF4A3","EIF4E","EIF4EBP1","EIF4G1","ERN1","ERO1L","EXOC2","EXOSC1","EXOSC10","EXOSC2","EXOSC4","EXOSC5","EXOSC9","FKBP14","FUS","GEMIN4","GOSR2","H2AFX","HERPUD1","HSP90B1","HSPA5","HSPA9","HYOU1","IARS","IFIT1","IGFBP1","IMP3","KDELR3","KHSRP","KIF5B","LSM1","LSM4","MTHFD2","NFYA","NFYB","NHP2","NOLC1","NOP14","NOP56","NPM1","OBFC2A","PAIP1","PARN","PDIA5","PDIA6","POP4","PREB","PSAT1","RPS14","RRP9","SDAD1","SEC11A","SEC31A","SERP1","SHC1","SKIV2L2","SLC1A4","SLC30A5","SLC7A5","SPCS1","SPCS3","SRPR","SRPRB","SSR1","STC2","TARS","TATDN2","TSPYL2","TTC37","TUBB2A","VEGFA","WFS1","WIPI1","XBP1","XPOT","YIF1A","YWHAZ","ZBTB17"))

mtor<-list(c("ABCF2","ACACA","ACLY","ACSL3","ACTR2","ACTR3","ADD3","ADIPOR2","AK4","ALDOA","ARPC5L","ASNS","ATP2A2","ATP5G1","ATP6V1D","AURKA","BCAT1","BHLHE40","BTG2","BUB1","CACYBP","CALR","CANX","CCNF","CCNG1","CCT6A","CD9","CDC25A","CDKN1A","CFP","COPS5","CORO1A","CTH","CTSC","CXCR4","CYB5B","CYP51A1","DAPP1","DDIT3","DDIT4","DDX39A","DHCR24","DHCR7","DHFR","EBP","EDEM1","EEF1E1","EGLN3","EIF2S2","ELOVL5","ELOVL6","ENO1","EPRS","ERO1L","ETF1","FADS1","FADS2","FAM129A","FDXR","FGL2","FKBP2","G6PD","GAPDH","GBE1","GCLC","GGA2","GLA","GLRX","GMPS","GOT1","GPI","GSK3B","GSR","GTF2H1","HK2","HMBS","HMGCR","HMGCS1","HPRT1","HSP90B1","HSPA4","HSPA5","HSPA9","HSPD1","HSPE1","IDH1","IDI1","IFI30","IFRD1","IGFBP5","IMMT","INSIG1","ITGB2","LDHA","LDLR","LGMN","LTA4H","M6PR","MAP2K3","MCM2","MCM4","ME1","MLLT11","MTHFD2","MTHFD2L","NAMPT","NFIL3","NFKBIB","NFYC","NMT1","NUFIP1","NUP205","NUPR1","P4HA1","PDAP1","PDK1","PFKL","PGK1","PGM1","PHGDH","PIK3R3","PITPNB","PLK1","PLOD2","PNO1","PNP","POLR3G","PPA1","PPIA","PPP1R15A","PRDX1","PSAT1","PSMA3","PSMA4","PSMB5","PSMC2","PSMC4","PSMC6","PSMD12","PSMD13","PSMD14","PSME3","PSMG1","PSPH","QDPR","RAB1A","RDH11","RIT1","RPA1","RPN1","RRM2","RRP9","SC5DL","SCD","SDF2L1","SEC11A","SERP1","SERPINH1","SHMT2","SKAP2","SLA","SLC1A4","SLC1A5","SLC2A1","SLC2A3","SLC37A4","SLC6A6","SLC7A11","SLC7A5","SLC9A3R1","SORD","SQLE","SQSTM1","SRD5A1","SSR1","STARD4","STC1","STIP1","SYTL2","TBK1","TCEA1","TES","TFRC","TM7SF2","TMEM97","TOMM40","TPI1","TRIB3","TUBA4A","TUBG1","TXNRD1","UBE2D3","UCHL5","UFM1","UNG","USO1","VLDLR","WARS","XBP1","YKT6"))

lipmeta<-list(c("AADAT","ACAA1","ACAA2","ACADL","ACADM","ACADS","ACADVL","ACAT2","ACO2","ACOT2","ACOT8","ACOX1","ACSL1","ACSL4","ACSL5","ACSM3","ACSS1","ADH1C","ADH7","ADIPOR2","ADSL","ALAD","ALDH1A1","ALDH3A1","ALDH3A2","ALDH9A1","ALDOA","AOC3","APEX1","AQP7","AUH","BCKDHB","BLVRA","BMPR1B","BPHL","CA2","CA4","CA6","CBR1","CBR3","CCDC58","CD1D","CD36","CEL","CIDEA","CPOX","CPT1A","CPT2","CRAT","CRYZ","CYP1A1","CYP4A11","CYP4A22","D2HGDH","DECR1","DHCR24","DLD","DLST","ECH1","ECHS1","ECI1","ECI2","EHHADH","ELOVL5","ENO2","ENO3","EPHX1","ERP29","ETFDH","FABP1","FABP2","FASN","FH","FMO1","G0S2","GABARAPL1","GAD2","GAPDHS","GCDH","GLUL","GPD1","GPD2","GRHPR","GSTZ1","H2AFZ","HADH","HADHB","HAO2","HCCS","HIBCH","HMGCL","HMGCS1","HMGCS2","HPGD","HSD17B10","HSD17B11","HSD17B4","HSD17B7","HSDL2","HSP90AA1","HSPH1","IDH1","IDH3B","IDH3G","IDI1","IL4I1","INMT","LDHA","LGALS1","LTC4S","MAOA","MCEE","MDH1","MDH2","ME1","METAP1","MGLL","MIF","MLYCD","NBN","NCAPH2","NSDHL","NTHL1","ODC1","OSTC","PCBD1","PDHA1","PDHB","PPARA","PRDX6","PSME1","PTPRG","PTS","RAP1GDS1","RDH11","RDH16","REEP6","RETSAT","S100A10","SDHA","SDHC","SDHD","SERINC1","SETD8","SLC22A5","SMS","SUCLA2","SUCLG1","SUCLG2","TDO2","TP53INP2","UBE2L6","UGDH","UROD","UROS","VNN1","XIST","YWHAH"))

lipres<-list(c("AANAT","AARD","ABCA1","ABCA2","ABCA3","ABCB4","ABCC1","ABCC8","ABCG1","ABHD2","ABL1","ABL2","ACACA","ACER2","ACOD1","ACP5","ACR","ACSBG1","ACSL1","ADAM15","ADAM17","ADAM9","ADAMTS13","ADCY1","ADCY2","ADCY3","ADCY5","ADCY6","ADCY8","ADCYAP1R1","ADH5","ADIPOQ","ADTRP","AGL","AHR","AICDA","AIFM1","AKAP12","AKAP8","AKIRIN2","AKR1C1","AKR1C2","AKR1C3","AKR1C4","AKT1","ALAD","ALAS1","ALDH1A2","ALPL","ANKK1","ANKRD1","ANKRD13C","ANXA1","APOA4","AQP1","AQP3","AR","AREG","ARID5A","ARNT2","ARPC1B","ASCL1","ASS1","ASXL1","ATM","ATP1A1","ATP1A2","ATP1A3","ATP4B","ATP5F1A","AVP","AVPR1A","AXIN2","AXL","B2M","BAD","BCHE","BCL10","BCL2","BCL2L11","BCR","BDKRB1","BGLAP","BLVRA","BMAL1",
"BMI1","BMP6","BMP7","BOLA3","BPI","BRCA1","BRINP1","BRINP2","BRINP3","BTG2","BTK","C1QTNF4","CA3","CA9","CACTIN","CAD","CALCOCO1","CALCR","CALM3","CALR","CAMP","CAPN2","CARD16","CARD17P","CARD8","CARD9","CARM1","CARTPT","CASP1","CASP3","CASP7","CASP8","CASP9","CASR","CAT","CAV1","CAV3","CBL","CCDC62","CCL19","CCL2","CCL21","CCL27","CCL28","CCL3","CCNA2","CCNB1","CCND1","CCR5","CCR7","CD14","CD180","CD200","CD274","CD36","CD38","CD4","CD40","CD55","CD6","CD68","CD80","CD86","CD96","CDC73","CDK12","CDK19","CDK4","CDKN2D","CDO1","CDON","CEBPB","CEBPE","CES1","CFLAR","CFTR","CHMP5","CITED1","CLDN1","CLDN4","CLOCK","CMPK2","CNOT1","CNOT2","CNOT9","CNR2","COL1A1","COL6A1","COMT",
"CPN1","CPS1","CPT1A","CREB1","CREBRF","CRH","CRHBP","CRY1","CRY2","CRYAB","CSF2","CSF2RB","CSF3","CSN1S1","CST11","CTNNB1","CTR9","CTSG",
"CTSH","CX3CL1","CX3CR1","CXCL10","CXCL13","CXCL5","CXCL6","CXCL8","CXCL9","CYBA","CYBB","CYP19A1","CYP1A1","CYP24A1","CYP26A1","CYP26B1","CYP27B1","CYP7A1","CYP7B1","CYP8B1","DAB2","DAB2IP","DAG1","DAXX","DDIT4","DDRGK1","DDX17","DDX18","DDX5","DDX54","DEFA1","DEFA1B","DEFA3","DEFB104A","DEFB104B","DEFB114","DEFB118","DGAT2","DGKQ","DHH","DIO2","DKK1","DNAAF2","DNAAF4","DNMT3A","DRD2","DSG1",
"DUSP1","DUSP10","DYNAP","E2F1","EDN1","EDNRB","EEF2","EFNA5","EFNB2","EGFR","EGLN2","EIF4E","ELANE","ELK1","ENDOG","ENO2","EP300","EPHA3","EPHB2","EPO","ERBIN","ERRFI1","ESR1","ESR2","ESRRA","ESRRB","ESRRG","ETNPPL","F2R","F7","FABP1","FABP3","FAM107A","FAM210B","FASLG","FBP1","FBXO3","FBXO32","FCAR","FDX1","FER","FES","FFAR1","FFAR2","FFAR3","FGF10","FGF23","FGFR2","FGFR4","FIS1","FKBP4","FKRP","FLT3","FMO1","FOS","FOSB","FOSL2","FOXA1","FOXH1","FOXO1","FOXO3","FOXP1","FOXP3","FSHR","FZD10","FZD4","FZD7","GABRB1","GATA1","GATA2","GATA4","GATA6","GBA1","GBP2","GBP3","GBP5","GCH1","GDAP1","GDAP2","GFI1","GH1","GHR","GHRHR","GHSR","GIPR","GIT1","GKN2","GLB1","GLDC","GNAI1","GNAQ","GNAS","GNB1","GNG2","GNRH1","GOT1","GPBAR1","GPER1","GPI","GPLD1","GPR155","GPR83","GPRIN3","GPX1","GPX3","GPX4","GRAMD1A","GRAMD1B",
"GRAMD1C","GRIA1","GRM5","GSK3A","GSK3B","GSTCD","GSTP1","H2AZ1","HADHB","HAND2","HAVCR2","HCK","HCN2","HDAC1","HDAC2","HDAC3","HDAC5","HDAC6","HES1","HEYL","HMGA2","HMGB1","HMGB2","HMGCS2","HNRNPA0","HNRNPD","HNRNPU","HOXA10","HOXA11","HOXA13","HOXA2","HOXA9","HOXB13","HOXD13","HPGD","HSD11B2","HSD17B2","HSF1","HSPA1A","HSPA1B","HSPA8","HTR5A","HTRA2","ID3","IDH1","IDO1","IFNAR1","IGF1","IGF2R","IGFBP2","IGFBP7","IHH",
"IL10","IL10RA","IL12A","IL12B","IL12RB2","IL13","IL18","IL18BP","IL18R1","IL18RAP","IL1A","IL1B","IL1F10","IL1RN","IL22","IL23R","IL24","IL36A","IL36B","IL36G","IL36RN","IL37","IL6","ILDR1","INHBA","INHBB","INSIG1","INSIG2","IRAK1","IRAK2","IRAK3","IRAK4","IRF3","IRF8","IRGM","IRS1","ISL1","ITGA2","ITGAM","JAK2","JUN","JUNB","JUND","KANK2","KAT5","KCNJ8","KCNK10","KCNK2","KCNK4","KDM1A","KDM3A","KDM4C","KDM5D","KIF18A","KL","KLF4","KLF9","KLRC4-KLRK1","KLRK1","KMO","KMT2D","KRAS","LACRT","LANCL2","LATS1","LBH","LBP","LCAT","LCN10","LCN2","LCOR","LDLR","LDOC1","LEP","LETMD1","LGALS9","LIAS","LILRA2","LILRB1","LILRB2","LIPA","LITAF","LMO3","LOX","LOXL1","LPAR1","LPL","LRAT","LRP6","LTA","LTF","LTK","LY86","LY96","LYN","MALT1","MAP1B","MAP2K1","MAP2K3","MAP2K7","MAP4K1","MAPK1","MAPK14","MAPK3","MAPK8","MAPKAPK2",
"MAPKAPK3","MBD2","MBD3","MBD4","MDK","MED1","MEF2C","MEIOSIN","MEST","METTL21C","MGARP","MGST1","MGST2","MICB","MIF","MIR125B1","MIR128-1","MIR140","MIR142","MIR146A","MIR17","MIR182","MIR185","MIR187","MIR20A","MIR21","MIR223","MIR224","MIR342","MIR433","MIR6869","MIR766","MIR92A1","MIR96","MLC1","MMP15","MMP2","MMP3","MMP8","MMP9","MN1","MPO","MRC1","MSTN","MSX2","MT-ND3","MTDH","MYD88","MYOD1","MYOG","NAGLU","NASP","NCF1","NCOA1","NCOA2","NCOA3","NCOA4","NCOR1","NCOR2","NDUFA13","NEDD4","NEFL","NEUROD1","NFE2L1","NFKB1","NFKB2","NFKBIA","NFKBIB","NFKBIL1","NFKBIZ","NKX2-2","NKX3-1","NLRP3","NLRP7","NOCT","NOD2","NODAL","NOS1","NOS2","NOS3","NOTCH1","NPAS4","NPC1","NQO1","NR0B1","NR1D1","NR1H3","NR1H4","NR2C1","NR2E1","NR2E3","NR2F2","NR3C1","NR3C2","NR4A1","NR4A3","NRIP1","NTRK3","NTSR1","NUGGC","OPRK1","OR51A2",
"OR51A4","OR51A7","OR51B2","OR51B4","OR51B5","OR51B6","OR51C1","OR51D1","OR51E1","OR51E2","OR51F1","OR51F2","OR51G1","OR51G2","OR51H1","OR51I1","OR51I2","OR51L1","OR51M1","OR51Q1","OR51T1","OR51V1","OR56A1","OR56A3","OR56A4","OR56A5","OR56B1","OR56B2","OR56B4","OSBPL7","OSR1","OTUD5","OVCA2","OXT","P2RX7","P2RY4","P2RY6","PABPN1","PADI2","PAF1","PAGR1","PAK1","PALM3","PAQR7","PAQR8","PARK7","PARP1","PAX2","PCK1",
"PCK2","PCNA","PDCD1LG2","PDCD4","PDCD7","PDE3A","PDE4B","PDK3","PDK4","PDX1","PELI1","PENK","PER1","PF4","PF4V1","PGR","PGRMC2","PHB1","PHB2","PHC1","PHEX","PIAS2","PID1","PIK3CA","PIM1","PIM3","PKN1","PLAA","PLCB1","PLCG2","PLN","PLPP1","PLSCR3","PLSCR4","PMEPA1","PMVK","POR","POU4F1","POU4F2","PPARA","PPARD","PPARG","PPARGC1B","PPBP","PPM1E","PPP1R9B","PPP5C","PRDX2","PRDX3","PRKAA1","PRKAA2","PRKCA","PRKCD","PRKCE","PRKD1","PRKN","PRMT2","PRPF8","PSPH","PTAFR","PTCH1","PTGDR","PTGDR2","PTGDS","PTGER1","PTGER2","PTGER4","PTGFR","PTGIR","PTH","PTK2B","PTK6","PTK7","PTPN11","PTPN22","PTPN6","PTPRC","PYCARD","RAMP3","RAN","RAP1A","RARA","RARG","RBBP7","RBFOX2","RBP4","RELA","REN","REST","RET","RGS9","RHOA","RHOXF1","RIPK2","RNF14","RNF6","RORA","RORB","RORC","RPL13A","RPS6KA3","RPS6KB1","RUVBL2","RWDD1","RXRA","RXRB","RXRG",
"S100A14","S100A7","S100A8","S100B","SAFB","SAFB2","SASH1","SBNO2","SCARB1","SCGB1A1","SCGB2A1","SCGB2A2","SCIMP","SCN11A","SCNN1A","SCNN1B","SCNN1D","SCNN1G","SELE","SELENOS","SELENOW","SELP","SERPINE1","SFRP1","SGK1","SH3RF1","SHPK","SHQ1","SIGIRR","SIRPA","SIRT1","SKP2","SLC10A3","SLC11A1","SLC12A3","SLC22A4","SLC34A1","SLC39A9","SLC5A5","SLC6A4","SLC7A5","SLIT2","SLIT3","SLPI","SMAD2","SMAD3","SMAD6",
"SMARCA4","SMARCD1","SMO","SMYD3","SNAI2","SNCA","SNRNP70","SNW1","SOCS2","SOD2","SOX10","SOX30","SOX9","SP100","SPHK2","SPI1","SPON2","SPP1","SRARP","SRC","SRD5A1","SRD5A2","SREBF1","SRR","SST","SSTR1","SSTR2","SSTR4","SSTR5",
"STAP1","STAT3","STAT5B","STC1","STC2","STK39","STRA8","STRN3","STXBP1","SYK","TAB2","TAC1","TACR1","TACR3","TADA3","TAF1","TAF7","TAT","TBX1","TBX2","TBXA2R","TBXAS1","TCF21","TCF7L2","TDO2","TEAD2","TESC","TFAP4","TFPI","TFRC","TGFB1","TGFB2","TGFB3","TGFBR1","TGFBR2","TGFBR3","THBS1","TICAM1","TICAM2","TIE1","TIFAB","TIRAP","TLR2","TLR4","TLR9","TMEM161A","TMF1","TNF","TNFAIP3","TNFRSF11A","TNFRSF1B","TNFSF4","TNIP1","TNIP2","TNIP3","TP63","TRAF6","TREM2","TRERF1","TRIB1","TRIM16","TRIM24","TRIM25","TRIM41","TRIM5","TRIM6","TRIM63","TRIM68","TRIML2","TRIP4","TSPO","TWF2","TXNIP","TYR","UBA5","UBE2L3","UBE3A","UBR5","UCN","UCN3","UCP1","UCP2","UCP3","UFL1","UFM1","UFSP2","UGT1A1","UGT1A10","UGT1A3","UGT1A4","UGT1A5","UGT1A6","UGT1A7",
"UGT1A8","UGT1A9","UMOD","UPF1","URI1","USP26","USP8","VCAM1","VDR","VIM","VPS11","VPS18","VPS4B","VPS54","WBP2","WDR83","WNT10B","WNT11","WNT2","WNT3","WNT3A","WNT5A","WNT5B","WNT6","WNT7A","WNT7B","WNT8A","WNT8B","WNT9A","WNT9B","XBP1","XPO1","XRN1","YAP1","YES1","YWHAH","YY1","ZBTB7A","ZC3H12A","ZDHHC7","ZFP36","ZFP36L1","ZFP36L2","ZMIZ1","ZNF35","ZNF366","ZNF683","ZNF703","ZNF764"))

wsg <- AddModuleScore(
object = wsg,
features = mtor,
name = 'mtoract'
)
wsg <- AddModuleScore(
object = wsg,
features = lipmeta,
name = 'lipmeta'
)
wsg <- AddModuleScore(
object = wsg,
features = unfoldpro,
name = 'unfoldpro'
)

wsg <- AddModuleScore(
object = wsg,
features = lipres,
name = 'lipres'
)

#Plot check
wsg <- FindNeighbors(wsg, reduction = "integrated.cca", dims = 1:40)
wsg <- FindClusters(wsg, resolution = 0.2)
wsg <- RunUMAP(wsg, dims = 1:40, reduction = "integrated.cca")

#saveRDS
saveRDS(wsg,file = "wsg_v1.RDS")

#Coilcell subet
Idents(wsg)<-wsg$celltype_sg
coil<-subset(wsg, idents=c("Myoepithelial","Dark cell", "Clear cell"))

#myoepithelial cell subset
myo<-subset(wsg, idents=c("Myoepithelial"))





