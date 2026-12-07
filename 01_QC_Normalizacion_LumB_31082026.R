# ============================================================
# 01_QC_Normalization.R
# CARGA + QC + FILTRADO + NORMALIZACION + PCA
# ============================================================

library(Seurat)
library(ggplot2)
library(patchwork)

set.seed(123)

# ============================================================
# DIRECTORIOS
# ============================================================

BASE_DIR <- "/Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs"

FINAL_DIR <- file.path(
  BASE_DIR,
  "SCRIPT_LuminalB_Final"
)

QC_DIR <- file.path(
  FINAL_DIR,
  "01_QC_Normalization"
)

OBJECTS_DIR <- file.path(
  FINAL_DIR,
  "objects"
)

dir.create(
  QC_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

dir.create(
  OBJECTS_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

# ============================================================
# CARGAR OBJETO RAW
# ============================================================

INPUT_OBJECT <- file.path(
  BASE_DIR,
  "SCRIPT_LuminalB_Complete",
  "obj_LuminalB_15samples_raw.rds"
)

if(!file.exists(INPUT_OBJECT)){
  stop(
    "No se encontro el objeto de entrada:\n",
    INPUT_OBJECT
  )
}

cat("\n========== CARGANDO OBJETO RAW ==========\n")
cat(INPUT_OBJECT,"\n")

obj_qc <- readRDS(INPUT_OBJECT)

if(!inherits(obj_qc,"Seurat")){
  stop("El archivo cargado no es un objeto Seurat.")
}

DefaultAssay(obj_qc) <- "RNA"

initial_genes <- nrow(obj_qc)
initial_spots <- ncol(obj_qc)

cat("\n========== OBJETO INICIAL ==========\n")
cat("Genes:",initial_genes,"\n")
cat("Spots:",initial_spots,"\n")

# ============================================================
# ASEGURAR sample_id
# ============================================================

if(!"sample_id" %in% colnames(obj_qc@meta.data)){
  
  if("orig.ident" %in% colnames(obj_qc@meta.data)){
    
    obj_qc$sample_id <- as.character(
      obj_qc$orig.ident
    )
    
  } else {
    
    stop(
      "El objeto no contiene sample_id ni orig.ident."
    )
  }
}

# ============================================================
# VERIFICAR patient_id
# ============================================================

if(!"patient_id" %in% colnames(obj_qc@meta.data)){
  stop(
    "El objeto no contiene patient_id."
  )
}

cat("\n========== SPOTS POR MUESTRA ==========\n")
print(table(obj_qc$sample_id))

cat("\n========== MUESTRAS POR PACIENTE ==========\n")

print(
  unique(
    obj_qc@meta.data[
      ,
      c(
        "sample_id",
        "patient_id"
      ),
      drop=FALSE
    ]
  )
)

# ============================================================
# DEFINIR REPLICA / CORTE SECUENCIAL
# ============================================================

replicate_map <- c(
  "SPA63"="R1",
  "SPA64"="R2",
  "SPA65"="R3",
  "SPA66"="R1",
  "SPA67"="R2",
  "SPA68"="R3",
  "SPA69"="R1",
  "SPA70"="R2",
  "SPA71"="R3",
  "SPA72"="R1",
  "SPA73"="R2",
  "SPA74"="R3",
  "SPA75"="R1",
  "SPA76"="R2",
  "SPA77"="R3"
)

obj_qc$replicate <- unname(
  replicate_map[
    as.character(obj_qc$sample_id)
  ]
)

if(any(is.na(obj_qc$replicate))){
  stop(
    "Hay muestras sin replica asignada."
  )
}

cat("\n========== ESTRUCTURA EXPERIMENTAL ==========\n")

print(
  unique(
    obj_qc@meta.data[
      ,
      c(
        "sample_id",
        "patient_id",
        "replicate"
      ),
      drop=FALSE
    ]
  )
)

cat("\n========== SPOTS POR PACIENTE Y REPLICA ==========\n")

print(
  table(
    obj_qc$patient_id,
    obj_qc$replicate
  )
)

# ============================================================
# DETECTAR GENES MITOCONDRIALES
# ============================================================

mt_ensembl <- c(
  "ENSG00000198888",
  "ENSG00000198763",
  "ENSG00000198804",
  "ENSG00000198712",
  "ENSG00000228253",
  "ENSG00000198899",
  "ENSG00000198938",
  "ENSG00000198840",
  "ENSG00000212907",
  "ENSG00000198886",
  "ENSG00000198786",
  "ENSG00000198695",
  "ENSG00000198727"
)

mt_symbol <- grep(
  "^MT-",
  rownames(obj_qc),
  value=TRUE
)

mt_ens_present <- intersect(
  mt_ensembl,
  rownames(obj_qc)
)

mt_genes <- unique(
  c(
    mt_symbol,
    mt_ens_present
  )
)

cat("\n========== GENES MITOCONDRIALES ==========\n")

cat(
  "Genes mitocondriales detectados:",
  length(mt_genes),
  "\n"
)

if(length(mt_genes)>0){
  
  obj_qc[["percent.mt"]] <- PercentageFeatureSet(
    obj_qc,
    features=mt_genes
  )
  
  use_mt <- TRUE
  
  cat("percent.mt calculado.\n")
  
} else {
  
  use_mt <- FALSE
  
  cat("No se detectaron genes mitocondriales.\n")
  cat("percent.mt NO se utilizara para este dataset.\n")
}

# ============================================================
# ESTADISTICAS QC
# ============================================================

cat("\n========== nFeature_RNA ==========\n")

print(
  summary(
    obj_qc$nFeature_RNA
  )
)

cat("\nQuantiles:\n")

print(
  quantile(
    obj_qc$nFeature_RNA,
    probs=c(
      0,
      .01,
      .05,
      .25,
      .50,
      .75,
      .95,
      .99,
      1
    ),
    na.rm=TRUE
  )
)

cat("\n========== nCount_RNA ==========\n")

print(
  summary(
    obj_qc$nCount_RNA
  )
)

cat("\nQuantiles:\n")

print(
  quantile(
    obj_qc$nCount_RNA,
    probs=c(
      0,
      .01,
      .05,
      .25,
      .50,
      .75,
      .95,
      .99,
      1
    ),
    na.rm=TRUE
  )
)

if(use_mt){
  
  cat("\n========== percent.mt ==========\n")
  
  print(
    summary(
      obj_qc$percent.mt
    )
  )
  
  cat("\nQuantiles:\n")
  
  print(
    quantile(
      obj_qc$percent.mt,
      probs=c(
        0,
        .01,
        .05,
        .25,
        .50,
        .75,
        .95,
        .99,
        1
      ),
      na.rm=TRUE
    )
  )
}

# ============================================================
# QC POR MUESTRA ANTES DEL FILTRADO
# ============================================================

sample_ids <- sort(
  unique(
    as.character(
      obj_qc$sample_id
    )
  )
)

qc_sample_before <- data.frame(
  sample_id=sample_ids,
  spots=NA_integer_,
  median_features=NA_real_,
  median_counts=NA_real_,
  median_mt=NA_real_,
  max_mt=NA_real_
)

for(i in seq_along(sample_ids)){
  
  sid <- sample_ids[i]
  
  idx <- obj_qc$sample_id == sid
  
  qc_sample_before$spots[i] <- sum(idx)
  
  qc_sample_before$median_features[i] <- median(
    obj_qc$nFeature_RNA[idx],
    na.rm=TRUE
  )
  
  qc_sample_before$median_counts[i] <- median(
    obj_qc$nCount_RNA[idx],
    na.rm=TRUE
  )
  
  if(use_mt){
    
    qc_sample_before$median_mt[i] <- median(
      obj_qc$percent.mt[idx],
      na.rm=TRUE
    )
    
    qc_sample_before$max_mt[i] <- max(
      obj_qc$percent.mt[idx],
      na.rm=TRUE
    )
  }
}

cat("\n========== QC POR MUESTRA ANTES ==========\n")

print(
  qc_sample_before,
  row.names=FALSE
)

write.csv(
  qc_sample_before,
  file.path(
    QC_DIR,
    "QC_Summary_By_Sample_Before_Filtering.csv"
  ),
  row.names=FALSE
)

# ============================================================
# METRICAS QC ANTES DEL FILTRADO
# ============================================================

if(use_mt){
  
  qc_before <- obj_qc@meta.data[
    ,
    c(
      "sample_id",
      "patient_id",
      "replicate",
      "nFeature_RNA",
      "nCount_RNA",
      "percent.mt"
    ),
    drop=FALSE
  ]
  
} else {
  
  qc_before <- obj_qc@meta.data[
    ,
    c(
      "sample_id",
      "patient_id",
      "replicate",
      "nFeature_RNA",
      "nCount_RNA"
    ),
    drop=FALSE
  ]
}

write.csv(
  qc_before,
  file.path(
    QC_DIR,
    "QC_Metrics_Before_Filtering.csv"
  ),
  row.names=FALSE
)

# ============================================================
# VIOLIN PLOTS ANTES DEL FILTRADO
# ============================================================

if(use_mt){
  
  qc_features <- c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt"
  )
  
  qc_height <- 12
  
} else {
  
  qc_features <- c(
    "nFeature_RNA",
    "nCount_RNA"
  )
  
  qc_height <- 9
}

p_qc_before <- VlnPlot(
  obj_qc,
  features=qc_features,
  group.by="sample_id",
  pt.size=0,
  ncol=1
) &
  theme(
    axis.text.x=element_text(
      angle=45,
      hjust=1
    )
  )

print(p_qc_before)

ggsave(
  filename=file.path(
    QC_DIR,
    "QC_ViolinPlots_Before_Filtering.png"
  ),
  plot=p_qc_before,
  width=12,
  height=qc_height,
  dpi=300,
  bg="white"
)

# ============================================================
# FILTRADO QC
# ============================================================

MIN_FEATURES <- 500
MIN_COUNTS <- 500
MAX_MT <- 20

spots_before <- ncol(obj_qc)

if(use_mt){
  
  cells_keep <- colnames(obj_qc)[
    obj_qc$nFeature_RNA >= MIN_FEATURES &
      obj_qc$nCount_RNA >= MIN_COUNTS &
      obj_qc$percent.mt <= MAX_MT
  ]
  
} else {
  
  cells_keep <- colnames(obj_qc)[
    obj_qc$nFeature_RNA >= MIN_FEATURES &
      obj_qc$nCount_RNA >= MIN_COUNTS
  ]
}

obj_qc <- subset(
  obj_qc,
  cells=cells_keep
)

spots_after <- ncol(obj_qc)

cat("\n========== FILTRADO QC ==========\n")

cat("Spots antes:",spots_before,"\n")
cat("Spots despues:",spots_after,"\n")
cat("Spots eliminados:",spots_before-spots_after,"\n")

cat(
  "Retencion:",
  round(
    100*spots_after/spots_before,
    2
  ),
  "%\n"
)

cat("\n========== SPOTS POR MUESTRA DESPUES ==========\n")

print(
  table(
    obj_qc$sample_id
  )
)

cat("\n========== SPOTS POR PACIENTE Y REPLICA DESPUES ==========\n")

print(
  table(
    obj_qc$patient_id,
    obj_qc$replicate
  )
)

# ============================================================
# QC POR MUESTRA DESPUES DEL FILTRADO
# ============================================================

sample_ids_after <- sort(
  unique(
    as.character(
      obj_qc$sample_id
    )
  )
)

qc_sample_after <- data.frame(
  sample_id=sample_ids_after,
  spots=NA_integer_,
  median_features=NA_real_,
  median_counts=NA_real_,
  median_mt=NA_real_,
  max_mt=NA_real_
)

for(i in seq_along(sample_ids_after)){
  
  sid <- sample_ids_after[i]
  
  idx <- obj_qc$sample_id == sid
  
  qc_sample_after$spots[i] <- sum(idx)
  
  qc_sample_after$median_features[i] <- median(
    obj_qc$nFeature_RNA[idx],
    na.rm=TRUE
  )
  
  qc_sample_after$median_counts[i] <- median(
    obj_qc$nCount_RNA[idx],
    na.rm=TRUE
  )
  
  if(use_mt){
    
    qc_sample_after$median_mt[i] <- median(
      obj_qc$percent.mt[idx],
      na.rm=TRUE
    )
    
    qc_sample_after$max_mt[i] <- max(
      obj_qc$percent.mt[idx],
      na.rm=TRUE
    )
  }
}

cat("\n========== QC POR MUESTRA DESPUES ==========\n")

print(
  qc_sample_after,
  row.names=FALSE
)

write.csv(
  qc_sample_after,
  file.path(
    QC_DIR,
    "QC_Summary_By_Sample_After_Filtering.csv"
  ),
  row.names=FALSE
)

# ============================================================
# METRICAS QC DESPUES DEL FILTRADO
# ============================================================

if(use_mt){
  
  qc_after <- obj_qc@meta.data[
    ,
    c(
      "sample_id",
      "patient_id",
      "replicate",
      "nFeature_RNA",
      "nCount_RNA",
      "percent.mt"
    ),
    drop=FALSE
  ]
  
} else {
  
  qc_after <- obj_qc@meta.data[
    ,
    c(
      "sample_id",
      "patient_id",
      "replicate",
      "nFeature_RNA",
      "nCount_RNA"
    ),
    drop=FALSE
  ]
}

write.csv(
  qc_after,
  file.path(
    QC_DIR,
    "QC_Metrics_After_Filtering.csv"
  ),
  row.names=FALSE
)

# ============================================================
# VIOLIN PLOTS DESPUES DEL FILTRADO
# ============================================================

p_qc_after <- VlnPlot(
  obj_qc,
  features=qc_features,
  group.by="sample_id",
  pt.size=0,
  ncol=1
) &
  theme(
    axis.text.x=element_text(
      angle=45,
      hjust=1
    )
  )

print(p_qc_after)

ggsave(
  filename=file.path(
    QC_DIR,
    "QC_ViolinPlots_After_Filtering.png"
  ),
  plot=p_qc_after,
  width=12,
  height=qc_height,
  dpi=300,
  bg="white"
)

# ============================================================
# NORMALIZACION
# ============================================================

cat("\n========== NORMALIZACION ==========\n")

obj_qc <- NormalizeData(
  obj_qc,
  normalization.method="LogNormalize",
  scale.factor=10000,
  verbose=FALSE
)

cat("NormalizeData completado.\n")

# ============================================================
# GENES ALTAMENTE VARIABLES
# ============================================================

cat("\n========== GENES VARIABLES ==========\n")

obj_qc <- FindVariableFeatures(
  obj_qc,
  selection.method="vst",
  nfeatures=3000,
  verbose=FALSE
)

cat(
  "HVGs iniciales:",
  length(
    VariableFeatures(obj_qc)
  ),
  "\n"
)

# ============================================================
# EXCLUIR MT / RPS / RPL
# ============================================================

genes_use <- VariableFeatures(
  obj_qc
)

genes_use <- genes_use[
  !grepl(
    "^MT-|^RPS|^RPL",
    genes_use
  )
]

genes_use <- setdiff(
  genes_use,
  mt_genes
)

VariableFeatures(
  obj_qc
) <- genes_use

cat(
  "HVGs finales:",
  length(
    VariableFeatures(obj_qc)
  ),
  "\n"
)

# ============================================================
# FIGURA HVGs
# ============================================================

hvg_info <- HVFInfo(
  obj_qc
)

hvg_info$gene <- rownames(
  hvg_info
)

mean_col <- grep(
  "mean",
  colnames(hvg_info),
  value=TRUE
)[1]

variance_col <- grep(
  "variance.standardized",
  colnames(hvg_info),
  value=TRUE
)[1]

if(is.na(mean_col) || is.na(variance_col)){
  stop(
    "No se encontraron las columnas necesarias en HVFInfo."
  )
}

hvg_plot_df <- data.frame(
  gene=hvg_info$gene,
  mean_expression=hvg_info[[mean_col]],
  standardized_variance=hvg_info[[variance_col]],
  variable=hvg_info$gene %in% VariableFeatures(obj_qc)
)

hvg_plot_df$mean_expression_plot <- log10(
  hvg_plot_df$mean_expression + 1
)

top_hvg <- head(
  VariableFeatures(obj_qc),
  10
)

label_df <- hvg_plot_df[
  hvg_plot_df$gene %in% top_hvg,
  ,
  drop=FALSE
]

p_hvg <- ggplot(
  hvg_plot_df,
  aes(
    x=mean_expression_plot,
    y=standardized_variance
  )
) +
  geom_point(
    aes(
      shape=variable
    ),
    alpha=0.45,
    size=1
  ) +
  geom_text(
    data=label_df,
    aes(
      label=gene
    ),
    size=3,
    check_overlap=TRUE,
    vjust=-0.6
  ) +
  labs(
    title="Highly Variable Features",
    x="log10(Mean expression + 1)",
    y="Standardized variance",
    shape="Variable feature"
  ) +
  theme_classic() +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold"
    )
  )

print(p_hvg)

ggsave(
  filename=file.path(
    QC_DIR,
    "Highly_Variable_Features.png"
  ),
  plot=p_hvg,
  width=8,
  height=6,
  dpi=300,
  bg="white"
)

# ============================================================
# ESCALADO
# ============================================================

cat("\n========== ESCALADO ==========\n")

obj_qc <- ScaleData(
  obj_qc,
  features=VariableFeatures(obj_qc),
  verbose=FALSE
)

cat("ScaleData completado.\n")

# ============================================================
# PCA
# ============================================================

cat("\n========== PCA ==========\n")

obj_qc <- RunPCA(
  obj_qc,
  features=VariableFeatures(obj_qc),
  npcs=30,
  verbose=FALSE
)

cat("PCA completado.\n")

# ============================================================
# ELBOW PLOT
# ============================================================

p_elbow <- ElbowPlot(
  obj_qc,
  ndims=30
) +
  ggtitle(
    "PCA - Elbow Plot"
  ) +
  theme_classic() +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold"
    )
  )

print(p_elbow)

ggsave(
  filename=file.path(
    QC_DIR,
    "PCA_ElbowPlot.png"
  ),
  plot=p_elbow,
  width=7,
  height=5,
  dpi=300,
  bg="white"
)

# ============================================================
# PCA POR MUESTRA
# ============================================================

p_pca_sample <- DimPlot(
  obj_qc,
  reduction="pca",
  group.by="sample_id",
  pt.size=0.6
) +
  ggtitle(
    "PCA by Sample"
  ) +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold"
    )
  )

print(p_pca_sample)

ggsave(
  filename=file.path(
    QC_DIR,
    "PCA_By_Sample.png"
  ),
  plot=p_pca_sample,
  width=9,
  height=7,
  dpi=300,
  bg="white"
)

# ============================================================
# PCA POR PACIENTE
# ============================================================

p_pca_patient <- DimPlot(
  obj_qc,
  reduction="pca",
  group.by="patient_id",
  pt.size=0.6
) +
  ggtitle(
    "PCA by Patient"
  ) +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold"
    )
  )

print(p_pca_patient)

ggsave(
  filename=file.path(
    QC_DIR,
    "PCA_By_Patient.png"
  ),
  plot=p_pca_patient,
  width=8,
  height=7,
  dpi=300,
  bg="white"
)

# ============================================================
# PCA POR REPLICA / CORTE
# ============================================================

p_pca_replicate <- DimPlot(
  obj_qc,
  reduction="pca",
  group.by="replicate",
  pt.size=0.6
) +
  ggtitle(
    "PCA by Sequential Section"
  ) +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold"
    )
  )

print(p_pca_replicate)

ggsave(
  filename=file.path(
    QC_DIR,
    "PCA_By_Replicate.png"
  ),
  plot=p_pca_replicate,
  width=8,
  height=7,
  dpi=300,
  bg="white"
)

# ============================================================
# RESUMEN FINAL
# ============================================================

qc_summary <- data.frame(
  metric=c(
    "Initial_genes",
    "Initial_spots",
    "Final_genes",
    "Final_spots",
    "Removed_spots",
    "Retention_percent",
    "Patients",
    "Samples",
    "Replicates_per_patient",
    "Min_nFeature_RNA",
    "Min_nCount_RNA",
    "Mitochondrial_genes_detected",
    "Mitochondrial_filter_used",
    "Max_percent_mt",
    "Variable_features",
    "Recommended_PCs"
  ),
  value=c(
    initial_genes,
    initial_spots,
    nrow(obj_qc),
    spots_after,
    spots_before-spots_after,
    round(
      100*spots_after/spots_before,
      2
    ),
    length(
      unique(
        obj_qc$patient_id
      )
    ),
    length(
      unique(
        obj_qc$sample_id
      )
    ),
    3,
    MIN_FEATURES,
    MIN_COUNTS,
    length(mt_genes),
    use_mt,
    if(use_mt) MAX_MT else NA,
    length(
      VariableFeatures(obj_qc)
    ),
    10
  )
)

write.csv(
  qc_summary,
  file.path(
    QC_DIR,
    "QC_Summary.csv"
  ),
  row.names=FALSE
)

# ============================================================
# GUARDAR ESTRUCTURA EXPERIMENTAL
# ============================================================

experimental_design <- unique(
  obj_qc@meta.data[
    ,
    c(
      "sample_id",
      "patient_id",
      "replicate"
    ),
    drop=FALSE
  ]
)

experimental_design <- experimental_design[
  order(
    experimental_design$patient_id,
    experimental_design$replicate
  ),
  ,
  drop=FALSE
]

write.csv(
  experimental_design,
  file.path(
    QC_DIR,
    "Experimental_Design.csv"
  ),
  row.names=FALSE
)

# ============================================================
# GUARDAR OBJETO FINAL
# ============================================================

OUTPUT_OBJECT <- file.path(
  OBJECTS_DIR,
  "obj_qc_normalized.rds"
)

saveRDS(
  obj_qc,
  OUTPUT_OBJECT
)

# ============================================================
# FIN
# ============================================================

cat("\n============================================\n")
cat("01_QC_Normalization COMPLETADO\n")
cat("============================================\n")

cat(
  "Genes:",
  nrow(obj_qc),
  "\n"
)

cat(
  "Spots:",
  ncol(obj_qc),
  "\n"
)

cat(
  "Pacientes:",
  length(
    unique(
      obj_qc$patient_id
    )
  ),
  "\n"
)

cat(
  "Muestras:",
  length(
    unique(
      obj_qc$sample_id
    )
  ),
  "\n"
)

cat(
  "Spots eliminados:",
  spots_before-spots_after,
  "\n"
)

cat(
  "Retencion:",
  round(
    100*spots_after/spots_before,
    2
  ),
  "%\n"
)

cat(
  "HVGs:",
  length(
    VariableFeatures(obj_qc)
  ),
  "\n"
)

cat(
  "PCs seleccionados por Elbow Plot: 1:10\n"
)

if(use_mt){
  
  cat(
    "Genes mitocondriales detectados:",
    length(mt_genes),
    "\n"
  )
  
  cat(
    "Filtro mitocondrial: SI\n"
  )
  
  cat(
    "Max percent.mt:",
    MAX_MT,
    "%\n"
  )
  
} else {
  
  cat(
    "Genes mitocondriales detectados: 0\n"
  )
  
  cat(
    "Filtro mitocondrial: NO\n"
  )
}

cat("\nObjeto guardado en:\n")
cat(OUTPUT_OBJECT,"\n")

cat("\nResultados guardados en:\n")
cat(QC_DIR,"\n")

cat("\n============================================\n")