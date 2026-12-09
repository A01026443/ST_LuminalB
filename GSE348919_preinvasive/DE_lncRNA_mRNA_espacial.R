# =============================================================================
# EXPRESIÓN DIFERENCIAL ESPACIAL: lncRNAs y mRNAs dentro del tejido
# Dataset: GSE348919 (Visium / Space Ranger, GRCh38)
#
# USO:
#   Una muestra:    Rscript DE_lncRNA_mRNA_espacial.R GSM10083686
#   Todas:          Rscript correr_todas_las_muestras.R
#   Desde RStudio:  definir sample_id <- "GSM..." antes de hacer source(),
#                   o se usa la muestra por defecto.
# =============================================================================
# Objetivo: identificar lncRNAs y mRNAs (protein-coding) diferencialmente
# expresados entre regiones/dominios del tejido, ubicarlos espacialmente y
# relacionarlos con los linajes celulares.
#
# Secciones:
#   0. Configuración
#   1. Paquetes y funciones auxiliares
#   2. Carga de datos Space Ranger
#   3. Anotación de biotipos (lncRNA vs mRNA)
#   4. Control de calidad y filtrado ............... FIG 01 violines QC
#   5. Normalización, PCA y clustering ............. FIG 02 PCA
#   6. Dominios espaciales (regiones) .............. FIG 03 mapas de dominios
#   7. Linajes celulares (firmas + deconvolución) .. FIG 04 tipos celulares / proporciones
#   8. Expresión diferencial
#   9. Separación lncRNA vs mRNA y tablas
#  10. Volcanos y heatmaps ......................... FIG 05, 06
#  11. Dot plots ................................... FIG 07
#  12. Mapas espaciales UP / DOWN .................. FIG 08
#  13. UMAPs (tipos celulares y DE) ................ FIG 09
#  14. Boxplots y gráficos de puntos comparativos .. FIG 10
#  15. (Opcional) lncRNAs espacialmente variables (Moran's I)
#  16. (Opcional) Co-expresión lncRNA–mRNA ......... FIG 11
#  17. Guardado y sessionInfo
#
# NOTA ESTADÍSTICA: es una sola muestra y los spots no son réplicas
# independientes; los p-valores están inflados. Usar los resultados para
# priorizar candidatos (ranking por logFC + pct), no como prueba formal.
# Para inferencia con réplicas: pseudobulk (DESeq2) entre muestras.
#
# NOTA LINAJES: en Visium cada spot (55 µm) mezcla varias células. El
# "linaje dominante" es la firma con mayor score en el spot, no una célula.
# =============================================================================


# =============================================================================
# 0. CONFIGURACIÓN ------------------------------------------------------------
# =============================================================================
base_dir  <- "~/Desktop/LAB INMEGEN lncRNAs/Datasets/GSE348919_spaceranger"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  sample_id <- args[1]
} else if (!exists("sample_id")) {
  sample_id <- "GSM10083696"          # muestra por defecto
}
data_dir  <- file.path(base_dir, sample_id)
out_dir   <- file.path(data_dir, "DE_lncRNA_mRNA_output")
message("==== Muestra: ", sample_id, " ====")

# Anotación de genes: tabla HGNC (locus_type) y, opcional, el GTF de la
# referencia de Space Ranger (más completo: incluye clones AC/AL/AP...).
hgnc_file <- "~/Desktop/LAB INMEGEN lncRNAs/hgnc_complete_set.txt"
gtf_file  <- NULL   # p.ej. ".../refdata-gex-GRCh38-2020-A/genes/genes.gtf"

# ¿Contar como lncRNA los genes con nombre de clon (AC012345.1) sin anotación
# HGNC? En GENCODE v32 la gran mayoría son lncRNA, pero no todos.
include_putative_lnc <- TRUE

# QC por spot
min_counts     <- 500
min_features   <- 250
max_pct_mt     <- 25
min_spots_gene <- 10        # gen detectado en al menos N spots

# Clustering
n_pcs      <- 30
resolution <- 0.5

# Agrupamiento para la DE:
#   "seurat"      -> clusters calculados en este script
#   "graphclust"  -> clusters de Space Ranger (analysis/clustering/...)
#   "custom"      -> CSV propio con columnas barcode,region (p.ej. tumor/estroma
#                    anotado por patología en Loupe)
group_source <- "seurat"
custom_regions_csv <- NULL

# Contrastes por pares opcionales (nombres de grupos tal como aparecen),
# p.ej. list(c("Tumor", "Estroma"), c("3", "5"))
pairwise_contrasts <- list()

# Linajes celulares: firmas de marcadores (tejido mamario). Editar según el
# tejido. Si se tiene una anotación por spot (RCTD, SingleR, patología...),
# dar un CSV con columnas barcode,celltype y se usará en lugar de las firmas.
celltype_csv <- NULL
lineage_markers <- list(
  Luminal_HR         = c("ESR1", "PGR", "GATA3", "FOXA1", "TFF1", "TFF3", "AGR2", "ANKRD30A", "XBP1"),
  Epitelial          = c("EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "CLDN4", "KRT7", "ELF3"),
  Basal_mioepitelial = c("KRT5", "KRT14", "KRT17", "TP63", "OXTR", "KRT6B", "MYLK", "ACTG2"),
  CAFs               = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP", "FBLN1"),
  PVL                = c("RGS5", "PDGFRB", "MCAM", "CSPG4", "MYH11", "TAGLN", "NOTCH3"),
  Endotelial         = c("PECAM1", "VWF", "CDH5", "CLDN5", "PLVAP", "EMCN", "RAMP2"),
  Adipocitos         = c("ADIPOQ", "PLIN1", "LEP", "CIDEA", "CIDEC", "LPL", "FABP4", "PLIN4"),
  Linfocitos_T       = c("CD3D", "CD3E", "CD2", "TRAC", "CD8A", "IL7R", "CD247", "NKG7"),
  Linfocitos_B       = c("MS4A1", "CD79A", "CD19", "BANK1", "CD22", "TCL1A"),
  # Sin inmunoglobulinas (IGKC/IGHG1...): son muy abundantes y difusas en el
  # tejido y harían que todos los spots parezcan plasmablastos.
  Plasmablastos      = c("MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "SDC1", "FKBP11"),
  Mieloides          = c("CD68", "CD163", "LYZ", "CD14", "C1QA", "C1QB", "AIF1", "FCGR3A"),
  Mastocitos         = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2", "HDC")
)
lineage_compartment <- c(
  Luminal_HR = "Epitelial", Epitelial = "Epitelial", Basal_mioepitelial = "Epitelial",
  CAFs = "Estromal", PVL = "Estromal", Endotelial = "Estromal", Adipocitos = "Estromal",
  Linfocitos_T = "Inmune", Linfocitos_B = "Inmune", Plasmablastos = "Inmune",
  Mieloides = "Inmune", Mastocitos = "Inmune")

# Linaje dominante: firma con el mayor score estandarizado (z entre spots);
# si ninguno supera este z, el spot queda "Indeterminado".
min_z_linaje <- 0.5

# Deconvolución de Space Ranger (topics no anotados) para proporciones;
# NULL para omitir.
deconv_k <- 8

# Expresión diferencial
# Prueba: "wilcox" (rápida) o "LR" (regresión logística corrigiendo por
# profundidad, nCount_Spatial). Usar "LR" si las regiones difieren mucho en
# UMIs/spot (ver tabla 05_resumen_conteos.csv), aunque es más lenta.
de_test      <- "wilcox"
padj_cut     <- 0.05
logfc_cut    <- 0.25     # avg_log2FC mínimo (en valor absoluto)
# Los lncRNAs se expresan menos y en menos spots: min.pct más bajo para ellos.
min_pct_mrna <- 0.10
min_pct_lnc  <- 0.05

# Figuras
top_n_plot   <- 10       # genes por región en heatmaps
top_n_dot    <- 5        # genes por región en dot plots
top_n_score  <- 30       # genes UP/DOWN usados para los scores espaciales
n_box_genes  <- 8        # genes en los boxplots
spot_size    <- 3.2      # tamaño de spot en los mapas espaciales (pt.size.factor)
# Orden de los "top genes" en las figuras:
#   "especificidad" -> |log2FC| x |pct.1 - pct.2| (genes específicos Y detectables)
#   "logfc"         -> solo |log2FC| (favorece lncRNAs muy raros)
orden_top    <- "especificidad"

run_moransi  <- TRUE     # requiere 'Rfast2' o 'ape'
run_coexpr   <- TRUE
n_lnc_coexpr <- 20       # top lncRNAs DE para co-expresión

set.seed(1234)


# =============================================================================
# 1. PAQUETES Y FUNCIONES AUXILIARES ------------------------------------------
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(ggrepel)
  library(ggpubr)
})
options(future.globals.maxSize = 4 * 1024^3)

data_dir <- path.expand(data_dir)
out_dir  <- path.expand(out_dir)
fig_dirs <- c(qc = "01_QC", pca = "02_PCA", dom = "03_dominios_espaciales",
              cel = "04_tipos_celulares", vol = "05_volcanos", hm = "06_heatmaps",
              dot = "07_dotplots", ud = "08_espacial_UP_DOWN", umap = "09_UMAPs",
              box = "10_boxplots_puntos", cox = "11_coexpresion")
dir.create(file.path(out_dir, "tablas"), showWarnings = FALSE, recursive = TRUE)
for (d in fig_dirs) dir.create(file.path(out_dir, "figuras", d), showWarnings = FALSE, recursive = TRUE)

# Guarda una figura ggplot en la carpeta de su familia
guardar <- function(p, familia, archivo, w = 8, h = 6) {
  ggsave(file.path(out_dir, "figuras", fig_dirs[[familia]], archivo), p,
         width = w, height = h, limitsize = FALSE)
}
pdf_de <- function(familia, archivo, w, h)
  pdf(file.path(out_dir, "figuras", fig_dirs[[familia]], archivo), width = w, height = h)

col_clase <- c(lncRNA = "#D55E00", mRNA = "#0072B2", n.s. = "grey80")
col_dir   <- c(UP = "#B2182B", DOWN = "#2166AC")
pal_div   <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
pal_lin   <- c(Luminal_HR = "#E41A1C", Epitelial = "#FB9A99", Basal_mioepitelial = "#FF7F00",
               CAFs = "#A65628", PVL = "#80B1D3", Endotelial = "#377EB8",
               Adipocitos = "#FFD92F", Linfocitos_T = "#4DAF4A", Linfocitos_B = "#B2DF8A",
               Plasmablastos = "#1B9E77", Mieloides = "#984EA3", Mastocitos = "#F781BF",
               Indeterminado = "grey80")
pal_comp  <- c(Epitelial = "#E41A1C", Estromal = "#A65628", Inmune = "#4DAF4A",
               Indeterminado = "grey80")

# Añade un module score con nombre limpio (sin el "1" de Seurat)
add_score <- function(obj, genes, name) {
  genes <- intersect(genes, rownames(obj))
  if (length(genes) < 3) return(obj)
  obj <- AddModuleScore(obj, features = list(genes), name = name,
                        assay = "Spatial", seed = 1)
  obj[[name]] <- obj[[paste0(name, "1")]]
  obj[[paste0(name, "1")]] <- NULL
  obj
}


# =============================================================================
# 2. CARGA DE DATOS SPACE RANGER ----------------------------------------------
# =============================================================================
obj <- Load10X_Spatial(data.dir = data_dir,
                       filename = "filtered_feature_bc_matrix.h5",
                       assay = "Spatial", slice = sample_id)
obj$sample <- sample_id
message(sprintf("Cargado: %d genes x %d spots", nrow(obj), ncol(obj)))

# Tabla de features (Ensembl ID <-> símbolo) en el mismo orden que el h5;
# Seurat hace make.unique() sobre los símbolos.
# Se lee del propio .h5 (no todas las muestras traen features.tsv.gz).
h5 <- hdf5r::H5File$new(file.path(data_dir, "filtered_feature_bc_matrix.h5"), mode = "r")
feat <- data.frame(ensembl_id   = h5[["matrix/features/id"]][],
                   symbol       = h5[["matrix/features/name"]][],
                   feature_type = h5[["matrix/features/feature_type"]][])
h5$close_all()
feat$gene <- make.unique(feat$symbol)
stopifnot(all(rownames(obj) %in% feat$gene))


# =============================================================================
# 3. ANOTACIÓN DE BIOTIPOS (lncRNA vs mRNA) -----------------------------------
# =============================================================================
# Prioridad: GTF (si se da) > HGNC por Ensembl ID > HGNC por símbolo >
# patrón de nombre.
feat$biotype_src <- NA_character_
feat$biotype     <- NA_character_

if (!is.null(gtf_file) && file.exists(path.expand(gtf_file))) {
  gtf <- readLines(path.expand(gtf_file))
  gtf <- gtf[grepl("\tgene\t", gtf, fixed = TRUE)]
  gid <- sub('.*gene_id "([^".]+).*', "\\1", gtf)
  gty <- sub('.*gene_type "([^"]+)".*', "\\1", gtf)
  map <- setNames(gty, gid)
  feat$biotype <- unname(map[feat$ensembl_id])
  feat$biotype_src[!is.na(feat$biotype)] <- "GTF"
}

hgnc <- read.delim(path.expand(hgnc_file), quote = "", stringsAsFactors = FALSE)
hgnc <- hgnc[hgnc$status == "Approved", c("symbol", "locus_type", "ensembl_gene_id")]
hgnc$biotype <- dplyr::case_when(
  hgnc$locus_type == "RNA, long non-coding"      ~ "lncRNA",
  hgnc$locus_type == "gene with protein product" ~ "protein_coding",
  TRUE ~ paste0("other:", hgnc$locus_type))

by_ens <- setNames(hgnc$biotype, hgnc$ensembl_gene_id)
by_sym <- setNames(hgnc$biotype, hgnc$symbol)

idx <- is.na(feat$biotype) & feat$ensembl_id %in% names(by_ens)
feat$biotype[idx] <- by_ens[feat$ensembl_id[idx]]; feat$biotype_src[idx] <- "HGNC_ensembl"
idx <- is.na(feat$biotype) & feat$symbol %in% names(by_sym)
feat$biotype[idx] <- by_sym[feat$symbol[idx]];      feat$biotype_src[idx] <- "HGNC_symbol"

# Patrones de nomenclatura de lncRNAs (HGNC) para lo no resuelto
lnc_pattern   <- "^LINC\\d|^MIR\\d+HG|^SNHG\\d|-AS\\d+$|-DT$|-IT\\d+$|-OT\\d+$"
clone_pattern <- "^(A[CLP]|BX|CR|CU|FP|Z)\\d+\\.\\d+$"
idx <- is.na(feat$biotype) & grepl(lnc_pattern, feat$symbol)
feat$biotype[idx] <- "lncRNA"; feat$biotype_src[idx] <- "nombre"
idx <- is.na(feat$biotype) & grepl(clone_pattern, feat$symbol)
feat$biotype[idx] <- "lncRNA_putativo"; feat$biotype_src[idx] <- "clon"
feat$biotype[is.na(feat$biotype)] <- "sin_anotar"

# Clase final usada en el análisis
lnc_classes <- c("lncRNA", if (include_putative_lnc) "lncRNA_putativo")
feat$gene_class <- dplyr::case_when(
  feat$biotype %in% lnc_classes    ~ "lncRNA",
  feat$biotype == "protein_coding" ~ "mRNA",
  TRUE                             ~ "otro")

print(table(feat$biotype_src, feat$gene_class, useNA = "ifany"))
write.csv(feat, file.path(out_dir, "tablas/00_anotacion_genes.csv"), row.names = FALSE)
gene_class <- setNames(feat$gene_class, feat$gene)


# =============================================================================
# 4. CONTROL DE CALIDAD Y FILTRADO --------------------------------------------
# =============================================================================
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
cnt <- LayerData(obj, assay = "Spatial", layer = "counts")
obj$nCount_lncRNA <- Matrix::colSums(cnt[gene_class[rownames(cnt)] == "lncRNA", ])
obj$nCount_mRNA   <- Matrix::colSums(cnt[gene_class[rownames(cnt)] == "mRNA", ])
obj$pct_lncRNA    <- 100 * obj$nCount_lncRNA / obj$nCount_Spatial
obj$pasa_QC <- obj$nCount_Spatial >= min_counts & obj$nFeature_Spatial >= min_features &
               obj$percent.mt <= max_pct_mt
qc_vars <- c("nCount_Spatial", "nFeature_Spatial", "percent.mt", "pct_lncRNA")
qc_cut  <- list(nCount_Spatial = min_counts, nFeature_Spatial = min_features,
                percent.mt = max_pct_mt, pct_lncRNA = NA)

# FIG 01a: violines QC antes del filtrado, con los umbrales marcados
p_qc <- wrap_plots(lapply(qc_vars, function(v) {
  p <- VlnPlot(obj, v, pt.size = 0.1, group.by = "sample") + NoLegend() +
    labs(x = NULL)
  if (!is.na(qc_cut[[v]])) p <- p + geom_hline(yintercept = qc_cut[[v]], linetype = 2, colour = "red")
  p
}), ncol = 4)
guardar(p_qc, "qc", "01a_QC_violin_prefiltro.pdf", 12, 4.5)

# FIG 01b: QC en el espacio y spots que no pasan el filtro
p_sp <- SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, qc_vars, ncol = 4) /
  SpatialDimPlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, group.by = "pasa_QC", cols = c(`TRUE` = "grey70", `FALSE` = "red"))
guardar(p_sp, "qc", "01b_QC_espacial.pdf", 16, 9)

# FIG 01c: relación UMIs vs genes y UMIs de lncRNA vs mRNA
p_sc <- FeatureScatter(obj, "nCount_Spatial", "nFeature_Spatial", group.by = "pasa_QC") +
  FeatureScatter(obj, "nCount_mRNA", "nCount_lncRNA", group.by = "pasa_QC")
guardar(p_sc, "qc", "01c_QC_scatter.pdf", 11, 4.5)

n0 <- ncol(obj)
obj <- subset(obj, subset = pasa_QC)
genes_keep <- rownames(obj)[Matrix::rowSums(LayerData(obj, assay = "Spatial", layer = "counts") > 0) >= min_spots_gene]
obj <- subset(obj, features = genes_keep)
message(sprintf("QC: %d -> %d spots; %d genes detectados en >= %d spots",
                n0, ncol(obj), nrow(obj), min_spots_gene))
print(table(gene_class[rownames(obj)]))


# =============================================================================
# 5. NORMALIZACIÓN, PCA Y CLUSTERING ------------------------------------------
# =============================================================================
# SCTransform para clustering; LogNormalize en "Spatial" para la DE
# (más interpretable para genes de baja expresión como los lncRNAs).
obj <- NormalizeData(obj, assay = "Spatial", verbose = FALSE)
obj <- SCTransform(obj, assay = "Spatial", verbose = FALSE)
obj <- RunPCA(obj, assay = "SCT", verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "pca", dims = 1:n_pcs, verbose = FALSE)
obj <- FindClusters(obj, resolution = resolution, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "pca", dims = 1:n_pcs, verbose = FALSE)

# FIG 02a: varianza explicada y cargas de los primeros PCs
guardar(ElbowPlot(obj, ndims = 50) + geom_vline(xintercept = n_pcs, linetype = 2) +
          labs(title = "Varianza por PC"), "pca", "02a_PCA_elbow.pdf", 6, 4.5)
guardar(VizDimLoadings(obj, dims = 1:4, reduction = "pca", ncol = 4, nfeatures = 20),
        "pca", "02b_PCA_loadings.pdf", 16, 6)
pdf_de("pca", "02c_PCA_heatmaps_PC1-6.pdf", 10, 9)
DimHeatmap(obj, dims = 1:6, cells = 500, balanced = TRUE, fast = TRUE)
dev.off()


# =============================================================================
# 6. DOMINIOS ESPACIALES (REGIONES) -------------------------------------------
# =============================================================================
gc_file <- file.path(data_dir, "analysis/clustering/gene_expression_graphclust/clusters.csv")
if (group_source == "graphclust" && !file.exists(gc_file)) {
  warning(sample_id, ": no hay clusters de Space Ranger; se usan los de Seurat")
  group_source <- "seurat"
}
if (group_source == "graphclust") {
  gc <- read.csv(gc_file)
  obj$region <- factor(gc$Cluster[match(colnames(obj), gc$Barcode)])
} else if (group_source == "custom") {
  reg <- read.csv(path.expand(custom_regions_csv))
  obj$region <- factor(reg$region[match(colnames(obj), reg$barcode)])
} else {
  obj$region <- obj$seurat_clusters
}
obj <- subset(obj, cells = colnames(obj)[!is.na(obj$region)])
Idents(obj) <- "region"
regiones <- levels(obj$region)
print(table(obj$region))

# FIG 03a: mapa de dominios + UMAP
p_dom <- SpatialDimPlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, group.by = "region", label = TRUE, label.size = 4,
                        repel = TRUE) + labs(fill = "Región") +
  DimPlot(obj, group.by = "region", label = TRUE) + labs(title = "UMAP por región")
guardar(p_dom, "dom", "03a_dominios_espaciales.pdf", 13, 6)

# FIG 03b: cada dominio resaltado por separado
p_hl <- SpatialDimPlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, cells.highlight = CellsByIdentities(obj), facet.highlight = TRUE,
                       ncol = min(4, length(regiones)))
guardar(p_hl, "dom", "03b_dominios_individuales.pdf",
        4 * min(4, length(regiones)), 4.5 * ceiling(length(regiones) / 4))

# FIG 03c: QC por dominio (profundidad y % lncRNA)
p_qcr <- VlnPlot(obj, qc_vars, group.by = "region", pt.size = 0, ncol = 4) &
  stat_summary(fun = median, geom = "point", size = 1.5, colour = "black")
guardar(p_qcr, "qc", "01d_QC_violin_por_region.pdf", 14, 4.5)

# FIG 02d: PCA coloreado por región y profundidad (aquí ya existen las regiones)
p_pca <- DimPlot(obj, reduction = "pca", group.by = "region") +
  DimPlot(obj, reduction = "pca", group.by = "region", dims = c(3, 4)) +
  FeaturePlot(obj, "nCount_Spatial", reduction = "pca") +
  FeaturePlot(obj, "pct_lncRNA", reduction = "pca")
guardar(p_pca, "pca", "02d_PCA_regiones_QC.pdf", 12, 10)


# =============================================================================
# 7. LINAJES CELULARES --------------------------------------------------------
# =============================================================================
DefaultAssay(obj) <- "Spatial"
lineage_markers <- lapply(lineage_markers, intersect, rownames(obj))
lineage_markers <- lineage_markers[lengths(lineage_markers) >= 3]
lin_names <- names(lineage_markers)
for (ln in lin_names) obj <- add_score(obj, lineage_markers[[ln]], paste0("score_", ln))
score_cols <- paste0("score_", lin_names)
S <- as.matrix(obj[[]][, score_cols]); colnames(S) <- lin_names

if (!is.null(celltype_csv)) {
  ct <- read.csv(path.expand(celltype_csv))
  obj$linaje <- ct$celltype[match(colnames(obj), ct$barcode)]
  obj$linaje[is.na(obj$linaje)] <- "Indeterminado"
} else {
  # Los scores de distintas firmas no están en la misma escala: se
  # estandarizan entre spots y se elige la firma más enriquecida en el spot.
  Z <- scale(S)
  obj$linaje <- ifelse(apply(Z, 1, max) >= min_z_linaje,
                       lin_names[max.col(Z, ties.method = "first")], "Indeterminado")
}
obj$compartimento <- ifelse(obj$linaje %in% names(lineage_compartment),
                            lineage_compartment[obj$linaje], "Indeterminado")
lv <- intersect(names(pal_lin), unique(obj$linaje))
lv <- c(lv, setdiff(unique(obj$linaje), lv))
obj$linaje <- factor(obj$linaje, levels = lv)
pal_lin_use <- if (all(lv %in% names(pal_lin))) pal_lin[lv] else
  setNames(scales::hue_pal()(length(lv)), lv)

# FIG 04a: mapas espaciales de linaje dominante y compartimento
p_lin <- SpatialDimPlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, group.by = "linaje", cols = pal_lin_use) + labs(fill = "Linaje") +
  SpatialDimPlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, group.by = "compartimento", cols = pal_comp) + labs(fill = "Compartimento")
guardar(p_lin, "cel", "04a_linajes_espacial.pdf", 14, 6)

# FIG 04b: score de cada firma en el tejido
guardar(SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, score_cols, ncol = 4) & theme(legend.position = "right"),
        "cel", "04b_scores_linajes_espacial.pdf", 18, 4.5 * ceiling(length(score_cols) / 4))

# FIG 04c: dot plot de los marcadores de linaje por región
guardar(DotPlot(obj, features = lineage_markers, assay = "Spatial") + RotatedAxis() +
          theme(strip.text.x = element_text(angle = 90, size = 7)) +
          labs(title = "Marcadores de linaje por región"),
        "cel", "04c_dotplot_marcadores_linaje.pdf", 22, 5.5)

# FIG 04d: PROPORCIÓN DE LINAJES POR REGIÓN (barras apiladas)
prop_lin <- obj[[]] %>% count(region, linaje) %>% group_by(region) %>%
  mutate(prop = n / sum(n)) %>% ungroup()
prop_comp <- obj[[]] %>% count(region, compartimento) %>% group_by(region) %>%
  mutate(prop = n / sum(n)) %>% ungroup()
write.csv(prop_lin, file.path(out_dir, "tablas/08_proporcion_linajes_por_region.csv"), row.names = FALSE)

p_bar_lin <- ggplot(prop_lin, aes(region, prop, fill = linaje)) +
  geom_col(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal_lin_use) + scale_y_continuous(labels = scales::percent) +
  labs(x = "Región", y = "% de spots (linaje dominante)", fill = "Linaje",
       title = "Proporción de linajes por región") + theme_bw()
p_bar_comp <- ggplot(prop_comp, aes(region, prop, fill = compartimento)) +
  geom_col(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal_comp) + scale_y_continuous(labels = scales::percent) +
  labs(x = "Región", y = "% de spots", fill = "Compartimento",
       title = "Compartimentos por región") + theme_bw()
p_bar_tot <- obj[[]] %>% count(linaje) %>% mutate(prop = n / sum(n)) %>%
  ggplot(aes(reorder(linaje, prop), prop, fill = linaje)) + geom_col() + coord_flip() +
  scale_fill_manual(values = pal_lin_use, guide = "none") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "% de spots en el tejido", title = "Linajes en todo el tejido",
       subtitle = "Linaje dominante relativo (z-score); no es proporción absoluta") + theme_bw()
guardar(p_bar_lin + p_bar_comp + p_bar_tot + plot_layout(widths = c(1.2, 1, 1)),
        "cel", "04d_barras_proporcion_linajes.pdf", 18, 5.5)

# FIG 04e: proporciones de la deconvolución de Space Ranger (topics)
if (!is.null(deconv_k)) {
  f_dc <- file.path(data_dir, sprintf("deconvolution/deconvolution_k%d/deconvolved_spots_k%d.csv",
                                      deconv_k, deconv_k))
  if (file.exists(f_dc)) {
    dc <- read.csv(f_dc, check.names = FALSE)
    dc <- dc[match(colnames(obj), dc$Barcode), ]
    dc$region <- obj$region
    prop_dc <- dc %>% select(-Barcode) %>%
      pivot_longer(-region, names_to = "topic", values_to = "prop") %>%
      group_by(region, topic) %>% summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop")
    write.csv(prop_dc, file.path(out_dir, "tablas/09_proporcion_deconvolucion_por_region.csv"),
              row.names = FALSE)
    guardar(ggplot(prop_dc, aes(region, prop, fill = topic)) + geom_col(colour = "white") +
              scale_y_continuous(labels = scales::percent) +
              labs(x = "Región", y = "Proporción media por spot", fill = NULL,
                   title = sprintf("Deconvolución Space Ranger (k = %d)", deconv_k)) +
              theme_bw(), "cel", "04e_barras_deconvolucion.pdf", 8, 5.5)
  }
}

# FIG 04f: heatmap del score medio de cada linaje por región
lin_mean <- obj[[]] %>% group_by(region) %>% summarise(across(all_of(score_cols), mean)) %>%
  as.data.frame()
rownames(lin_mean) <- lin_mean$region
lin_mat <- t(as.matrix(lin_mean[, score_cols])); rownames(lin_mat) <- lin_names
pdf_de("cel", "04f_heatmap_scores_linaje_region.pdf", 6, 5)
pheatmap(lin_mat, scale = "row", cluster_cols = FALSE, color = pal_div,
         main = "Score medio de linaje por región (z-score)")
dev.off()


# =============================================================================
# 8. EXPRESIÓN DIFERENCIAL ----------------------------------------------------
# =============================================================================
DefaultAssay(obj) <- "Spatial"
genes_test <- rownames(obj)[gene_class[rownames(obj)] %in% c("lncRNA", "mRNA")]

# 8a. Uno-vs-resto: cada región contra el resto del tejido.
# Se usa el min.pct más permisivo (lncRNA) y se filtra por clase después.
latent <- if (de_test == "LR") "nCount_Spatial" else NULL
de_all <- FindAllMarkers(obj, assay = "Spatial", features = genes_test,
                         test.use = de_test, latent.vars = latent, only.pos = FALSE,
                         min.pct = min(min_pct_lnc, min_pct_mrna),
                         logfc.threshold = 0.1, verbose = FALSE)
de_all$contraste <- paste0(de_all$cluster, "_vs_resto")

# 8b. Contrastes por pares definidos en la configuración
de_pairs <- lapply(pairwise_contrasts, function(cc) {
  r <- FindMarkers(obj, ident.1 = cc[1], ident.2 = cc[2], assay = "Spatial",
                   features = genes_test, test.use = de_test, latent.vars = latent,
                   min.pct = min(min_pct_lnc, min_pct_mrna),
                   logfc.threshold = 0.1, verbose = FALSE)
  r$gene <- rownames(r); r$cluster <- cc[1]
  r$contraste <- paste0(cc[1], "_vs_", cc[2])
  r
})
de_res <- bind_rows(de_all, de_pairs)


# =============================================================================
# 9. SEPARACIÓN lncRNA vs mRNA Y TABLAS ---------------------------------------
# =============================================================================
de_res <- de_res %>%
  mutate(cluster     = as.character(cluster),
         gene_class  = gene_class[gene],
         pct_max     = pmax(pct.1, pct.2),
         direccion   = ifelse(avg_log2FC > 0, "UP", "DOWN"),
         min_pct_req = ifelse(gene_class == "lncRNA", min_pct_lnc, min_pct_mrna),
         # Coherencia: un gen UP debe detectarse en MÁS spots de la región que
         # fuera (y viceversa). Evita falsos UP en regiones de baja profundidad,
         # donde la normalización infla los pocos conteos detectados.
         coherente   = sign(avg_log2FC) == sign(pct.1 - pct.2),
         significativo = p_val_adj < padj_cut & abs(avg_log2FC) >= logfc_cut &
                         pct_max >= min_pct_req & coherente) %>%
  left_join(feat[, c("gene", "ensembl_id", "biotype", "biotype_src")], by = "gene") %>%
  arrange(contraste, desc(avg_log2FC))

de_sig <- filter(de_res, significativo)
de_lnc <- filter(de_sig, gene_class == "lncRNA")
de_mrn <- filter(de_sig, gene_class == "mRNA")
de_ovr <- filter(de_sig, grepl("_vs_resto$", contraste))   # solo uno-vs-resto

write.csv(de_res, file.path(out_dir, "tablas/01_DE_todos_los_genes.csv"), row.names = FALSE)
write.csv(de_lnc, file.path(out_dir, "tablas/02_DE_lncRNAs_significativos.csv"), row.names = FALSE)
write.csv(de_mrn, file.path(out_dir, "tablas/03_DE_mRNAs_significativos.csv"), row.names = FALSE)

# lncRNAs específicos de región: UP en una sola región (uno-vs-resto)
lnc_especificos <- de_lnc %>%
  filter(direccion == "UP", grepl("_vs_resto$", contraste)) %>%
  group_by(gene) %>% filter(n() == 1) %>% ungroup() %>%
  arrange(cluster, desc(avg_log2FC))
write.csv(lnc_especificos, file.path(out_dir, "tablas/04_lncRNAs_especificos_de_region.csv"),
          row.names = FALSE)

prof <- obj[[]] %>% group_by(cluster = as.character(region)) %>%
  summarise(n_spots = n(), mediana_UMIs = median(nCount_Spatial),
            mediana_genes = median(nFeature_Spatial), linaje_principal =
              names(which.max(table(as.character(linaje)))))
resumen <- de_sig %>% count(contraste, cluster, gene_class, direccion) %>%
  pivot_wider(names_from = c(gene_class, direccion), values_from = n, values_fill = 0) %>%
  left_join(prof, by = "cluster")
print(resumen)
write.csv(resumen, file.path(out_dir, "tablas/05_resumen_conteos.csv"), row.names = FALSE)

# Top genes por región / clase / dirección (se reusa en varias figuras)
top_genes <- function(clase, dir, n, tab = de_ovr) {
  tab %>% filter(gene_class == clase, direccion == dir) %>%
    mutate(rank_score = if (orden_top == "especificidad")
      abs(avg_log2FC) * abs(pct.1 - pct.2) else abs(avg_log2FC)) %>%
    group_by(cluster) %>% slice_max(rank_score, n = n, with_ties = FALSE) %>% ungroup()
}


# =============================================================================
# 10. VOLCANOS Y HEATMAPS -----------------------------------------------------
# =============================================================================
# FIG 05a: número de genes DE (UP/DOWN) por región y clase
p_cnt <- de_sig %>% count(contraste, gene_class, direccion) %>%
  mutate(n = ifelse(direccion == "DOWN", -n, n)) %>%
  ggplot(aes(contraste, n, fill = gene_class)) +
  geom_col(position = "dodge") + geom_hline(yintercept = 0) +
  scale_fill_manual(values = col_clase) +
  labs(x = NULL, y = "Genes DE (UP > 0, DOWN < 0)", fill = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
guardar(p_cnt, "vol", "05a_conteos_DE.pdf", 9, 5)

# FIG 05b: volcano por contraste, lncRNA y mRNA coloreados
volcano <- function(d, titulo) {
  d <- d %>% mutate(nlp = pmin(-log10(p_val_adj + 1e-300), 300),
                    col = ifelse(significativo, gene_class, "n.s."))
  lab <- d %>% filter(significativo) %>% group_by(gene_class, direccion) %>%
    slice_max(abs(avg_log2FC), n = 6, with_ties = FALSE) %>% ungroup()
  ggplot(d, aes(avg_log2FC, nlp, colour = col)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_vline(xintercept = c(-logfc_cut, logfc_cut), linetype = 2, colour = "grey50") +
    geom_hline(yintercept = -log10(padj_cut), linetype = 2, colour = "grey50") +
    geom_text_repel(data = lab, aes(label = gene), size = 2.5, max.overlaps = 30,
                    show.legend = FALSE) +
    scale_colour_manual(values = col_clase) +
    labs(title = titulo, x = "avg log2FC", y = "-log10(p ajustado)", colour = NULL) +
    theme_bw()
}
vols <- lapply(unique(de_res$contraste), function(ct) {
  p <- volcano(filter(de_res, contraste == ct), ct)
  guardar(p, "vol", paste0("volcano_", ct, ".pdf"), 7, 6)
  p
})
guardar(wrap_plots(vols, ncol = 3, guides = "collect"), "vol", "05b_volcanos_todos.pdf",
        18, 5.5 * ceiling(length(vols) / 3))

# FIG 05c: volcanos solo de lncRNAs (para ver mejor su distribución)
vols_l <- lapply(unique(de_res$contraste), function(ct)
  volcano(filter(de_res, contraste == ct, gene_class == "lncRNA"), paste(ct, "- lncRNAs")))
guardar(wrap_plots(vols_l, ncol = 3, guides = "collect"), "vol", "05c_volcanos_lncRNAs.pdf",
        18, 5.5 * ceiling(length(vols_l) / 3))

# FIG 06a-b: heatmap de expresión promedio por región (top UP por región)
heat_prom <- function(clase, titulo, archivo) {
  g <- unique(top_genes(clase, "UP", top_n_plot)$gene)
  if (length(g) < 2) return(invisible(NULL))
  avg <- AggregateExpression(obj, features = g, assays = "Spatial", group.by = "region",
                             return.seurat = FALSE)$Spatial
  avg <- log1p(as.matrix(avg))
  colnames(avg) <- sub("^g", "", colnames(avg))
  avg <- avg[apply(avg, 1, sd) > 0, , drop = FALSE]
  pdf_de("hm", archivo, 6, max(4, 0.13 * nrow(avg) + 2))
  pheatmap(avg, scale = "row", cluster_cols = FALSE, cluster_rows = FALSE,
           fontsize_row = 6, main = titulo, color = pal_div)
  dev.off()
}
heat_prom("lncRNA", "Top lncRNAs UP por región (z-score)", "06a_heatmap_promedio_lncRNAs.pdf")
heat_prom("mRNA",   "Top mRNAs UP por región (z-score)",   "06b_heatmap_promedio_mRNAs.pdf")

# FIG 06c-d: heatmap a nivel de spot (submuestreo de 150 spots por región)
sub <- subset(obj, downsample = 150)
heat_spot <- function(clase, archivo) {
  g <- unique(top_genes(clase, "UP", top_n_dot)$gene)
  if (length(g) < 2) return(invisible(NULL))
  s <- ScaleData(sub, features = g, assay = "Spatial", verbose = FALSE)
  p <- DoHeatmap(s, features = g, assay = "Spatial", slot = "scale.data", size = 3) +
    scale_fill_gradientn(colours = c("#2166AC", "white", "#B2182B")) +
    theme(axis.text.y = element_text(size = 6)) +
    labs(title = paste("Top", clase, "UP por región (spots)"))
  guardar(p, "hm", archivo, 10, max(5, 0.12 * length(g) + 3))
}
heat_spot("lncRNA", "06c_heatmap_spots_lncRNAs.pdf")
heat_spot("mRNA",   "06d_heatmap_spots_mRNAs.pdf")

# FIG 06e: heatmap log2FC (región x gen) de lncRNAs UP y DOWN
g_fc <- unique(c(top_genes("lncRNA", "UP", 5)$gene, top_genes("lncRNA", "DOWN", 5)$gene))
if (length(g_fc) >= 2) {
  fc <- de_res %>% filter(gene %in% g_fc, grepl("_vs_resto$", contraste)) %>%
    select(gene, cluster, avg_log2FC) %>%
    pivot_wider(names_from = cluster, values_from = avg_log2FC, values_fill = 0)
  fcm <- as.matrix(fc[, -1]); rownames(fcm) <- fc$gene
  fcm <- fcm[, intersect(regiones, colnames(fcm)), drop = FALSE]
  lim <- max(abs(fcm))
  pdf_de("hm", "06e_heatmap_log2FC_lncRNAs_UP_DOWN.pdf", 6, max(4, 0.13 * nrow(fcm) + 2))
  pheatmap(fcm, cluster_cols = FALSE, fontsize_row = 6, color = pal_div,
           breaks = seq(-lim, lim, length.out = 101),
           main = "log2FC lncRNAs (región vs resto)")
  dev.off()
}


# =============================================================================
# 11. DOT PLOTS ---------------------------------------------------------------
# =============================================================================
dot_clase <- function(clase, archivo) {
  g <- unique(top_genes(clase, "UP", top_n_dot)$gene)
  if (length(g) == 0) return(invisible(NULL))
  p <- DotPlot(obj, features = g, assay = "Spatial") + RotatedAxis() +
    scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
    labs(title = sprintf("Top %d %s UP por región", top_n_dot, clase), x = NULL, y = "Región")
  guardar(p, "dot", archivo, max(8, 0.25 * length(g) + 3), 5)
}
dot_clase("lncRNA", "07a_dotplot_lncRNAs.pdf")
dot_clase("mRNA",   "07b_dotplot_mRNAs.pdf")

# FIG 07c: lncRNA y mRNA juntos, separados en paneles
g_l <- unique(top_genes("lncRNA", "UP", 3)$gene)
g_m <- unique(top_genes("mRNA",   "UP", 3)$gene)
if (length(g_l) > 0 && length(g_m) > 0) {
  p <- DotPlot(obj, features = list(lncRNA = g_l, mRNA = g_m), assay = "Spatial") +
    RotatedAxis() + scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
    labs(title = "Top 3 lncRNAs y mRNAs UP por región", x = NULL, y = "Región")
  guardar(p, "dot", "07c_dotplot_lncRNA_vs_mRNA.pdf", max(10, 0.25 * (length(g_l) + length(g_m)) + 3), 5)
}

# FIG 07d: lncRNAs DE por linaje dominante del spot
g_lin <- unique(top_genes("lncRNA", "UP", 3)$gene)
if (length(g_lin) > 0) {
  p <- DotPlot(obj, features = g_lin, group.by = "linaje", assay = "Spatial") + RotatedAxis() +
    scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
    labs(title = "lncRNAs DE según linaje dominante del spot", x = NULL, y = "Linaje")
  guardar(p, "dot", "07d_dotplot_lncRNAs_por_linaje.pdf", max(8, 0.25 * length(g_lin) + 4), 5.5)
}


# =============================================================================
# 12. MAPAS ESPACIALES UP / DOWN ----------------------------------------------
# =============================================================================
# Para cada región: score de los top genes UP y DOWN (lncRNA y mRNA) y los
# genes individuales más fuertes en cada dirección.
ud_cols <- c()
for (cl in regiones) {
  sets <- list(UP_lncRNA   = top_genes("lncRNA", "UP",   top_n_score) %>% filter(cluster == cl),
               DOWN_lncRNA = top_genes("lncRNA", "DOWN", top_n_score) %>% filter(cluster == cl),
               UP_mRNA     = top_genes("mRNA",   "UP",   top_n_score) %>% filter(cluster == cl),
               DOWN_mRNA   = top_genes("mRNA",   "DOWN", top_n_score) %>% filter(cluster == cl))
  scores <- c()
  for (s in names(sets)) {
    nm <- paste0("R", cl, "_", s)
    obj <- add_score(obj, sets[[s]]$gene, nm)
    if (nm %in% colnames(obj[[]])) scores <- c(scores, nm)
  }
  ud_cols <- c(ud_cols, scores)
  genes_ind <- unlist(lapply(sets, function(x) head(x$gene, 1)))
  feats <- c(scores, genes_ind)
  if (length(feats) == 0) next
  p <- SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, features = feats, ncol = 4) +
    plot_annotation(title = paste("Región", cl, ": scores y genes top UP / DOWN"),
                    subtitle = paste("Genes:", paste(names(genes_ind), genes_ind, sep = "=",
                                                     collapse = "  ")))
  guardar(p, "ud", paste0("08_region_", cl, "_UP_DOWN.pdf"), 18, 4.8 * ceiling(length(feats) / 4))
}

# FIG 08 resumen: score UP de lncRNAs de todas las regiones en un panel
up_l <- grep("_UP_lncRNA$", ud_cols, value = TRUE)
if (length(up_l) > 0)
  guardar(SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, up_l, ncol = 4), "ud", "08_resumen_scores_UP_lncRNA.pdf",
          18, 4.8 * ceiling(length(up_l) / 4))
dn_l <- grep("_DOWN_lncRNA$", ud_cols, value = TRUE)
if (length(dn_l) > 0)
  guardar(SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, dn_l, ncol = 4), "ud", "08_resumen_scores_DOWN_lncRNA.pdf",
          18, 4.8 * ceiling(length(dn_l) / 4))

# Mapas de los lncRNAs más específicos de cada región
for (cl in regiones) {
  g <- lnc_especificos %>% filter(cluster == cl) %>% slice_max(avg_log2FC, n = 4) %>% pull(gene)
  if (length(g) == 0) next
  p <- SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, features = g, ncol = length(g)) +
    plot_annotation(title = paste("Región", cl, "- lncRNAs específicos"))
  guardar(p, "ud", paste0("08_lncRNAs_especificos_region_", cl, ".pdf"), 4.5 * length(g), 5)
}


# =============================================================================
# 13. UMAPs (TIPOS CELULARES Y EXPRESIÓN DIFERENCIAL) -------------------------
# =============================================================================
# FIG 09a: UMAP por región, linaje y compartimento
p_u <- DimPlot(obj, group.by = "region", label = TRUE) + labs(title = "Región") +
  DimPlot(obj, group.by = "linaje", cols = pal_lin_use) + labs(title = "Linaje dominante") +
  DimPlot(obj, group.by = "compartimento", cols = pal_comp) + labs(title = "Compartimento")
guardar(p_u, "umap", "09a_UMAP_region_linaje.pdf", 19, 5.5)

# FIG 09b: UMAP de los scores de linaje
guardar(FeaturePlot(obj, score_cols, ncol = 4, order = TRUE) &
          scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B"),
        "umap", "09b_UMAP_scores_linaje.pdf", 18, 4.5 * ceiling(length(score_cols) / 4))

# FIG 09c-d: UMAP de los lncRNAs y mRNAs DE (top 1 UP por región)
umap_genes <- function(clase, archivo) {
  g <- unique(top_genes(clase, "UP", 1)$gene)
  if (length(g) == 0) return(invisible(NULL))
  guardar(FeaturePlot(obj, g, ncol = 4, order = TRUE) & theme(plot.title = element_text(size = 10)),
          "umap", archivo, 18, 4.5 * ceiling(length(g) / 4))
}
umap_genes("lncRNA", "09c_UMAP_top_lncRNAs_UP.pdf")
umap_genes("mRNA",   "09d_UMAP_top_mRNAs_UP.pdf")

# FIG 09e: UMAP de los scores UP / DOWN de lncRNAs y mRNAs
if (length(ud_cols) > 0)
  guardar(FeaturePlot(obj, ud_cols, ncol = 4, order = TRUE) &
            scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") &
            theme(plot.title = element_text(size = 9)),
          "umap", "09e_UMAP_scores_UP_DOWN.pdf", 18, 4.3 * ceiling(length(ud_cols) / 4))

# FIG 09f: % de UMIs de lncRNA en el UMAP
guardar(FeaturePlot(obj, c("pct_lncRNA", "nCount_lncRNA"), order = TRUE),
        "umap", "09f_UMAP_carga_lncRNA.pdf", 10, 4.5)


# =============================================================================
# 14. BOXPLOTS Y GRÁFICOS DE PUNTOS COMPARATIVOS ------------------------------
# =============================================================================
pal_reg <- setNames(scales::hue_pal()(length(regiones)), regiones)

# FIG 10a-b: expresión de los top genes por región (Kruskal-Wallis).
# Los lncRNAs son dispersos (muchos ceros): violín + puntos + media (rombo
# negro) y % de spots con detección arriba de cada grupo.
box_genes <- function(clase, archivo) {
  g <- head(unique(top_genes(clase, "UP", 1)$gene), n_box_genes)
  if (length(g) == 0) return(invisible(NULL))
  d <- FetchData(obj, vars = c("region", g), layer = "data") %>%
    pivot_longer(-region, names_to = "gene", values_to = "expr")
  det <- d %>% group_by(gene, region) %>%
    summarise(pct = sprintf("%.0f%%", 100 * mean(expr > 0)), ymax = max(expr), .groups = "drop") %>%
    group_by(gene) %>% mutate(ymax = max(ymax) * 1.08) %>% ungroup()
  p <- ggplot(d, aes(region, expr, fill = region)) +
    geom_violin(scale = "width", linewidth = 0.2, alpha = 0.5) +
    geom_jitter(data = filter(d, expr > 0), width = 0.2, size = 0.3, alpha = 0.5) +
    geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3, fill = "white") +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2, fill = "black") +
    geom_text(data = det, aes(region, ymax, label = pct), inherit.aes = FALSE, size = 2.3) +
    stat_compare_means(method = "kruskal.test", label = "p.format", size = 2.8,
                       label.y.npc = 0.82) +
    facet_wrap(~gene, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = pal_reg, guide = "none") +
    labs(x = "Región", y = "Expresión (log-normalizada)",
         title = sprintf("Top %s UP por región", clase)) + theme_bw()
  guardar(p, "box", archivo, 14, 3.5 * ceiling(length(g) / 4))
}
box_genes("lncRNA", "10a_boxplot_top_lncRNAs.pdf")
box_genes("mRNA",   "10b_boxplot_top_mRNAs.pdf")

# FIG 10c: boxplots de los scores de linaje por región
d_lin <- obj[[]] %>% select(region, all_of(score_cols)) %>%
  pivot_longer(-region, names_to = "linaje", values_to = "score") %>%
  mutate(linaje = sub("^score_", "", linaje))
p <- ggplot(d_lin, aes(region, score, fill = region)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  facet_wrap(~linaje, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = pal_reg, guide = "none") +
  labs(x = "Región", y = "Module score", title = "Scores de linaje por región") + theme_bw()
guardar(p, "box", "10c_boxplot_scores_linaje.pdf", 14, 3.2 * ceiling(length(score_cols) / 4))

# FIG 10d: carga de lncRNA por región y por linaje
p <- (ggplot(obj[[]], aes(region, pct_lncRNA, fill = region)) +
        geom_boxplot(outlier.size = 0.3) +
        stat_compare_means(method = "kruskal.test", size = 3) +
        scale_fill_manual(values = pal_reg, guide = "none") +
        labs(x = "Región", y = "% UMIs de lncRNA") + theme_bw()) +
  (ggplot(obj[[]], aes(linaje, pct_lncRNA, fill = linaje)) +
     geom_boxplot(outlier.size = 0.3) +
     stat_compare_means(method = "kruskal.test", size = 3) +
     scale_fill_manual(values = pal_lin_use, guide = "none") +
     labs(x = "Linaje dominante", y = "% UMIs de lncRNA") + theme_bw() +
     theme(axis.text.x = element_text(angle = 45, hjust = 1)))
guardar(p, "box", "10d_boxplot_pct_lncRNA.pdf", 13, 5)

# FIG 10e: puntos comparativos de log2FC lncRNA vs mRNA en cada región
d_fc <- de_ovr %>% mutate(cluster = factor(cluster, levels = regiones))
if (nrow(d_fc) > 0) {
  p <- ggplot(d_fc, aes(cluster, avg_log2FC, colour = gene_class)) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.7),
               size = 0.6, alpha = 0.5) +
    geom_boxplot(aes(fill = gene_class), outlier.shape = NA, alpha = 0.2,
                 position = position_dodge(0.7), width = 0.6, colour = "black", linewidth = 0.3) +
    scale_colour_manual(values = col_clase) + scale_fill_manual(values = col_clase) +
    labs(x = "Región", y = "avg log2FC (genes DE)", colour = NULL, fill = NULL,
         title = "Magnitud del cambio: lncRNA vs mRNA por región") + theme_bw()
  guardar(p, "box", "10e_puntos_log2FC_lncRNA_vs_mRNA.pdf", 11, 5.5)

  # FIG 10f: % de spots que detectan el gen dentro vs fuera de la región
  p <- ggplot(d_fc, aes(pct.2, pct.1, colour = gene_class)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(size = 0.6, alpha = 0.6) +
    facet_wrap(~cluster, ncol = 4) +
    scale_colour_manual(values = col_clase) +
    labs(x = "% spots fuera de la región", y = "% spots en la región", colour = NULL,
         title = "Detección de genes DE: dentro vs fuera de cada región") + theme_bw()
  guardar(p, "box", "10f_puntos_pct_dentro_vs_fuera.pdf", 13, 3.5 * ceiling(length(regiones) / 4))

  # FIG 10g: lollipop de los top lncRNAs UP y DOWN por región
  d_lol <- bind_rows(top_genes("lncRNA", "UP", 5), top_genes("lncRNA", "DOWN", 5)) %>%
    mutate(etiqueta = paste0(gene, " (", cluster, ")"),
           etiqueta = reorder(etiqueta, avg_log2FC))
  if (nrow(d_lol) > 0) {
    p <- ggplot(d_lol, aes(avg_log2FC, etiqueta, colour = direccion)) +
      geom_segment(aes(x = 0, xend = avg_log2FC, yend = etiqueta), linewidth = 0.4) +
      geom_point(aes(size = pct_max)) +
      facet_wrap(~cluster, scales = "free_y", ncol = 4) +
      scale_colour_manual(values = col_dir) + scale_size(range = c(1, 3.5)) +
      labs(x = "avg log2FC", y = NULL, size = "% spots", colour = NULL,
           title = "Top lncRNAs UP / DOWN por región") +
      theme_bw() + theme(axis.text.y = element_text(size = 6))
    guardar(p, "box", "10g_lollipop_lncRNAs_UP_DOWN.pdf", 16, 3.8 * ceiling(length(regiones) / 4))
  }
}


# =============================================================================
# 15. (OPCIONAL) lncRNAs ESPACIALMENTE VARIABLES (Moran's I) -----------------
# =============================================================================
# Independiente de los clusters: detecta lncRNAs con patrón espacial
# (gradientes, nichos pequeños) que la DE por región puede perder.
if (run_moransi) {
  if (requireNamespace("Rfast2", quietly = TRUE) || requireNamespace("ape", quietly = TRUE)) {
    lnc_expr <- genes_test[gene_class[genes_test] == "lncRNA"]
    det <- Matrix::rowMeans(LayerData(obj, assay = "Spatial", layer = "counts")[lnc_expr, ] > 0)
    lnc_expr <- names(det)[det >= min_pct_lnc]
    obj <- FindSpatiallyVariableFeatures(obj, assay = "Spatial", features = lnc_expr,
                                         selection.method = "moransi", verbose = FALSE)
    mi <- obj[["Spatial"]][[]]
    mi_cols <- grep("moransi", colnames(mi), value = TRUE)
    svg_lnc <- mi[lnc_expr, mi_cols, drop = FALSE]
    svg_lnc$gene <- rownames(svg_lnc)
    svg_lnc <- svg_lnc[order(-svg_lnc[[grep("observed", mi_cols, value = TRUE)[1]]]), ]
    write.csv(svg_lnc, file.path(out_dir, "tablas/06_lncRNAs_espacialmente_variables_moransi.csv"),
              row.names = FALSE)
    guardar(SpatialFeaturePlot(obj, pt.size.factor = spot_size, image.alpha = 0.6, features = head(svg_lnc$gene, 8), ncol = 4),
            "ud", "08_top_lncRNAs_moransi.pdf", 16, 9)
  } else {
    message("Moran's I omitido: instala 'Rfast2' o 'ape'.")
  }
}


# =============================================================================
# 16. (OPCIONAL) CO-EXPRESIÓN lncRNA–mRNA ------------------------------------
# =============================================================================
# Correlación de Spearman entre los lncRNAs DE más fuertes y los mRNAs DE,
# a través de los spots. Sugiere programas/funciones asociadas a cada lncRNA.
if (run_coexpr && nrow(de_lnc) > 0 && nrow(de_mrn) > 0) {
  lnc_sel <- de_lnc %>% filter(direccion == "UP") %>%
    slice_max(avg_log2FC, n = n_lnc_coexpr, with_ties = FALSE) %>% pull(gene) %>% unique()
  mrn_sel <- unique(de_mrn$gene)
  X <- as.matrix(LayerData(obj, assay = "Spatial", layer = "data")[c(lnc_sel, mrn_sel), ])
  cmat <- cor(t(X[lnc_sel, , drop = FALSE]), t(X[mrn_sel, , drop = FALSE]), method = "spearman")
  coexpr <- as.data.frame(as.table(cmat)) %>%
    setNames(c("lncRNA", "mRNA", "rho")) %>%
    mutate(across(c(lncRNA, mRNA), as.character)) %>%
    group_by(lncRNA) %>% slice_max(abs(rho), n = 20, with_ties = FALSE) %>% ungroup() %>%
    arrange(lncRNA, desc(abs(rho)))
  write.csv(coexpr, file.path(out_dir, "tablas/07_coexpresion_lncRNA_mRNA.csv"), row.names = FALSE)

  # FIG 11a: heatmap de correlaciones
  top_m <- coexpr %>% group_by(lncRNA) %>% slice_max(abs(rho), n = 3) %>% pull(mRNA) %>% unique()
  pdf_de("cox", "11a_heatmap_coexpresion.pdf",
         max(6, 0.15 * length(top_m) + 3), max(4, 0.18 * length(lnc_sel) + 2))
  pheatmap(cmat[, top_m, drop = FALSE], fontsize = 6, main = "Spearman lncRNA vs mRNA DE",
           color = pal_div, breaks = seq(-1, 1, length.out = 101))
  dev.off()

  # FIG 11b: gráficos de puntos por spot de los 6 pares más correlacionados
  pares <- coexpr %>% slice_max(rho, n = 6, with_ties = FALSE)
  pp <- lapply(seq_len(nrow(pares)), function(i) {
    d <- data.frame(x = X[pares$mRNA[i], ], y = X[pares$lncRNA[i], ], region = obj$region)
    ggplot(d, aes(x, y, colour = region)) + geom_point(size = 0.6, alpha = 0.6) +
      geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.5) +
      scale_colour_manual(values = pal_reg) +
      labs(x = pares$mRNA[i], y = pares$lncRNA[i],
           title = sprintf("rho = %.2f", pares$rho[i])) + theme_bw()
  })
  guardar(wrap_plots(pp, ncol = 3, guides = "collect"), "cox", "11b_puntos_pares_lncRNA_mRNA.pdf",
          14, 4 * ceiling(length(pp) / 3))
}


# =============================================================================
# 17. GUARDADO Y SESSIONINFO --------------------------------------------------
# =============================================================================
write.csv(obj[[]], file.path(out_dir, "tablas/10_metadata_spots.csv"))
saveRDS(obj, file.path(out_dir, paste0(sample_id, "_seurat_DE.rds")))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

message("\n==== RESUMEN ====")
message(sprintf("Spots analizados: %d | Regiones: %d", ncol(obj), length(regiones)))
message(sprintf("lncRNAs DE únicos: %d | mRNAs DE únicos: %d",
                length(unique(de_lnc$gene)), length(unique(de_mrn$gene))))
message(sprintf("lncRNAs específicos de una sola región: %d", nrow(lnc_especificos)))
message("Resultados en: ", out_dir)
