# ============================================================
# SCRIPT 06
# LUMINAL B
# UMAP TOP 5 mRNA Y TOP 5 lncRNA
#
# OUTPUTS:
# 1. UMAP individual de TOP 5 lncRNAs
# 2. Figura agrupada TOP 5 lncRNAs
# 3. UMAP individual de TOP 5 mRNAs
# 4. Figura agrupada TOP 5 mRNAs
# 5. UMAP dominante ARGMAX TOP 5 lncRNAs
# 6. UMAP dominante ARGMAX TOP 5 mRNAs
# 7. Figura ARGMAX combinada A + B
# ============================================================

rm(list=ls())
gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

set.seed(1234)

# ============================================================
# 1. RUTAS
# ============================================================

BASE_DIR <- "/Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs/SCRIPT_LuminalB_Final"

INPUT_RDS <- file.path(
  BASE_DIR,
  "objects",
  "obj_spatial_complete.rds"
)

DE_FILE <- file.path(
  BASE_DIR,
  "05_Healthy_vs_LuminalB",
  "04_Tables",
  "ALL_CellTypes_DE_LuminalB_vs_Healthy.csv"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "06_UMAP_Markers"
)

INDIVIDUAL_LNC_DIR <- file.path(
  OUT_DIR,
  "01_Individual_Markers",
  "lncRNA"
)

INDIVIDUAL_MRNA_DIR <- file.path(
  OUT_DIR,
  "01_Individual_Markers",
  "mRNA"
)

ARGMAX_DIR <- file.path(
  OUT_DIR,
  "02_Dominant_Gene_Argmax"
)

TABLE_DIR <- file.path(
  OUT_DIR,
  "03_Tables"
)

DIRS <- c(
  OUT_DIR,
  INDIVIDUAL_LNC_DIR,
  INDIVIDUAL_MRNA_DIR,
  ARGMAX_DIR,
  TABLE_DIR
)

invisible(
  lapply(
    DIRS,
    dir.create,
    recursive=TRUE,
    showWarnings=FALSE
  )
)

# ============================================================
# 2. PARAMETROS
# ============================================================

N_TOP <- 5

# ============================================================
# 3. COLORES
# ============================================================

EXPRESSION_COLORS <- c(
  "#2166AC",
  "white",
  "#B2182B"
)

ARGMAX_COLORS <- c(
  "#E64B35",
  "#4DBBD5",
  "#00A087",
  "#3C5488",
  "#F3E500"
)

# ============================================================
# 4. CARGAR OBJETO
# ============================================================

message("========== CARGANDO OBJETO ==========")

obj <- readRDS(
  INPUT_RDS
)

cat(
  "\nObjeto:",
  nrow(obj),
  "genes x",
  ncol(obj),
  "spots\n"
)

# ============================================================
# 5. CARGAR RESULTADOS DE SCRIPT 05
# ============================================================

message(
  "========== CARGANDO RESULTADOS DE =========="
)

if(!file.exists(DE_FILE)){
  stop(
    "No existe el archivo DE:\n",
    DE_FILE
  )
}

de <- read.csv(
  DE_FILE,
  stringsAsFactors=FALSE
)

required_cols <- c(
  "gene",
  "biotype",
  "logFC",
  "FDR",
  "significant"
)

missing_cols <- setdiff(
  required_cols,
  colnames(de)
)

if(length(missing_cols)>0){
  stop(
    "Faltan columnas en el archivo DE: ",
    paste(
      missing_cols,
      collapse=", "
    )
  )
}

# ============================================================
# 6. ASEGURAR FORMATO DE significant
# ============================================================

if(is.character(de$significant)){
  
  de$significant <- toupper(
    de$significant
  )=="TRUE"
}

# ============================================================
# 7. RANKING GLOBAL
#
# Si un gen aparece en varios cell types:
# - usamos su mejor FDR
# - usamos su mayor |log2FC|
#
# Priorizamos genes significativos.
# ============================================================

gene_ranking <- de |>
  group_by(
    gene,
    biotype
  ) |>
  summarise(
    significant_any=any(
      significant,
      na.rm=TRUE
    ),
    min_FDR=min(
      FDR,
      na.rm=TRUE
    ),
    max_abs_logFC=max(
      abs(logFC),
      na.rm=TRUE
    ),
    .groups="drop"
  ) |>
  filter(
    is.finite(min_FDR),
    is.finite(max_abs_logFC)
  ) |>
  arrange(
    desc(significant_any),
    min_FDR,
    desc(max_abs_logFC)
  )

# ============================================================
# 8. TOP 5 lncRNA Y TOP 5 mRNA
# ============================================================

TOP_LNCRNA <- gene_ranking |>
  filter(
    biotype=="lncRNA"
  ) |>
  slice_head(
    n=N_TOP
  ) |>
  pull(
    gene
  )

TOP_MRNA <- gene_ranking |>
  filter(
    biotype=="mRNA"
  ) |>
  slice_head(
    n=N_TOP
  ) |>
  pull(
    gene
  )

cat(
  "\nTOP 5 lncRNAs:\n"
)

print(
  TOP_LNCRNA
)

cat(
  "\nTOP 5 mRNAs:\n"
)

print(
  TOP_MRNA
)

# ============================================================
# 9. GUARDAR TOP GENES
# ============================================================

top_table <- bind_rows(
  
  gene_ranking |>
    filter(
      gene %in% TOP_LNCRNA
    ) |>
    mutate(
      Panel="lncRNA"
    ),
  
  gene_ranking |>
    filter(
      gene %in% TOP_MRNA
    ) |>
    mutate(
      Panel="mRNA"
    )
)

write.csv(
  top_table,
  file.path(
    TABLE_DIR,
    "Top5_mRNA_Top5_lncRNA.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 10. VERIFICAR UMAP
# ============================================================

cat(
  "\nReducciones disponibles:\n"
)

print(
  Reductions(obj)
)

if(!"umap" %in% Reductions(obj)){
  stop(
    "El objeto no contiene una reduccion llamada 'umap'."
  )
}

umap <- Embeddings(
  obj,
  reduction="umap"
)

if(ncol(umap)<2){
  stop(
    "La reduccion UMAP no tiene al menos dos dimensiones."
  )
}

# ============================================================
# 11. EXTRAER EXPRESION NORMALIZADA
# ============================================================

message(
  "========== EXTRAYENDO EXPRESION =========="
)

expr <- LayerData(
  obj,
  assay="RNA",
  layer="data"
)

# ============================================================
# 12. VERIFICAR TOP GENES EN OBJETO
# ============================================================

TOP_LNCRNA_AVAILABLE <- intersect(
  TOP_LNCRNA,
  rownames(expr)
)

TOP_MRNA_AVAILABLE <- intersect(
  TOP_MRNA,
  rownames(expr)
)

missing_lnc <- setdiff(
  TOP_LNCRNA,
  TOP_LNCRNA_AVAILABLE
)

missing_mrna <- setdiff(
  TOP_MRNA,
  TOP_MRNA_AVAILABLE
)

if(length(missing_lnc)>0){
  
  cat(
    "\nlncRNAs no encontrados en objeto:\n"
  )
  
  print(
    missing_lnc
  )
}

if(length(missing_mrna)>0){
  
  cat(
    "\nmRNAs no encontrados en objeto:\n"
  )
  
  print(
    missing_mrna
  )
}

if(length(TOP_LNCRNA_AVAILABLE)==0){
  stop(
    "Ninguno de los TOP lncRNA esta presente."
  )
}

if(length(TOP_MRNA_AVAILABLE)==0){
  stop(
    "Ninguno de los TOP mRNA esta presente."
  )
}

# ============================================================
# 13. DATA FRAME UMAP
# ============================================================

umap_df <- data.frame(
  spot=rownames(umap),
  UMAP_1=umap[,1],
  UMAP_2=umap[,2],
  stringsAsFactors=FALSE
)

common_spots <- intersect(
  umap_df$spot,
  colnames(expr)
)

umap_df <- umap_df[
  match(
    common_spots,
    umap_df$spot
  ),
  ,
  drop=FALSE
]

expr <- expr[
  ,
  common_spots,
  drop=FALSE
]

if(
  !identical(
    umap_df$spot,
    colnames(expr)
  )
){
  stop(
    "UMAP y expresion no estan alineados."
  )
}

cat(
  "\nSpots utilizados:",
  nrow(umap_df),
  "\n"
)

# ============================================================
# 14. FUNCION UMAP EXPRESION INDIVIDUAL
# ============================================================

make_expression_umap <- function(
    gene,
    point_size=0.65
){
  
  if(!gene %in% rownames(expr)){
    
    warning(
      "Gen no encontrado: ",
      gene
    )
    
    return(NULL)
  }
  
  df <- umap_df
  
  df$Expression <- as.numeric(
    expr[
      gene,
      df$spot
    ]
  )
  
  ggplot(
    df,
    aes(
      x=UMAP_1,
      y=UMAP_2,
      color=Expression
    )
  ) +
    
    geom_point(
      size=point_size,
      alpha=0.95
    ) +
    
    scale_color_gradientn(
      colors=EXPRESSION_COLORS
    ) +
    
    coord_fixed() +
    
    labs(
      title=gene,
      x="UMAP_1",
      y="UMAP_2",
      color="Expression"
    ) +
    
    theme_classic(
      base_size=13
    ) +
    
    theme(
      plot.title=element_text(
        face="bold",
        size=17,
        hjust=0.5
      ),
      axis.title=element_text(
        size=12
      ),
      legend.title=element_text(
        size=10
      ),
      legend.text=element_text(
        size=9
      )
    )
}

# ============================================================
# 15. TOP 5 lncRNA
# UMAP INDIVIDUAL
# ============================================================

message(
  "========== TOP 5 lncRNA =========="
)

lnc_plots <- lapply(
  TOP_LNCRNA_AVAILABLE,
  make_expression_umap
)

names(
  lnc_plots
) <- TOP_LNCRNA_AVAILABLE

# ------------------------------------------------------------
# GUARDAR CADA lncRNA
# ------------------------------------------------------------

for(g in TOP_LNCRNA_AVAILABLE){
  
  p <- make_expression_umap(
    g
  )
  
  ggsave(
    file.path(
      INDIVIDUAL_LNC_DIR,
      paste0(
        "UMAP_",
        g,
        ".png"
      )
    ),
    p,
    width=6,
    height=5,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    file.path(
      INDIVIDUAL_LNC_DIR,
      paste0(
        "UMAP_",
        g,
        ".pdf"
      )
    ),
    p,
    width=6,
    height=5
  )
}

# ============================================================
# 16. FIGURA AGRUPADA TOP 5 lncRNA
# ============================================================

p_lnc_combined <- wrap_plots(
  lnc_plots,
  nrow=1
) +
  plot_annotation(
    title="Top 5 lncRNAs | Luminal B",
    theme=theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=18
      )
    )
  )

ggsave(
  file.path(
    INDIVIDUAL_LNC_DIR,
    "UMAP_TOP5_lncRNA_Combined.png"
  ),
  p_lnc_combined,
  width=25,
  height=5.5,
  dpi=300,
  bg="white"
)

ggsave(
  file.path(
    INDIVIDUAL_LNC_DIR,
    "UMAP_TOP5_lncRNA_Combined.pdf"
  ),
  p_lnc_combined,
  width=25,
  height=5.5
)

# ============================================================
# 17. TOP 5 mRNA
# UMAP INDIVIDUAL
# ============================================================

message(
  "========== TOP 5 mRNA =========="
)

mrna_plots <- lapply(
  TOP_MRNA_AVAILABLE,
  make_expression_umap
)

names(
  mrna_plots
) <- TOP_MRNA_AVAILABLE

# ------------------------------------------------------------
# GUARDAR CADA mRNA
# ------------------------------------------------------------

for(g in TOP_MRNA_AVAILABLE){
  
  p <- make_expression_umap(
    g
  )
  
  ggsave(
    file.path(
      INDIVIDUAL_MRNA_DIR,
      paste0(
        "UMAP_",
        g,
        ".png"
      )
    ),
    p,
    width=6,
    height=5,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    file.path(
      INDIVIDUAL_MRNA_DIR,
      paste0(
        "UMAP_",
        g,
        ".pdf"
      )
    ),
    p,
    width=6,
    height=5
  )
}

# ============================================================
# 18. FIGURA AGRUPADA TOP 5 mRNA
# ============================================================

p_mrna_combined <- wrap_plots(
  mrna_plots,
  nrow=1
) +
  plot_annotation(
    title="Top 5 mRNAs | Luminal B",
    theme=theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=18
      )
    )
  )

ggsave(
  file.path(
    INDIVIDUAL_MRNA_DIR,
    "UMAP_TOP5_mRNA_Combined.png"
  ),
  p_mrna_combined,
  width=25,
  height=5.5,
  dpi=300,
  bg="white"
)

ggsave(
  file.path(
    INDIVIDUAL_MRNA_DIR,
    "UMAP_TOP5_mRNA_Combined.pdf"
  ),
  p_mrna_combined,
  width=25,
  height=5.5
)

# ============================================================
# 19. FUNCION ARGMAX
# ============================================================

make_argmax_umap <- function(
    genes,
    title,
    point_size=0.75
){
  
  genes_available <- intersect(
    genes,
    rownames(expr)
  )
  
  if(length(genes_available)<2){
    stop(
      "Se necesitan al menos dos genes para ARGMAX."
    )
  }
  
  mat <- as.matrix(
    expr[
      genes_available,
      umap_df$spot,
      drop=FALSE
    ]
  )
  
  dominant_index <- max.col(
    t(mat),
    ties.method="first"
  )
  
  dominant_gene <- genes_available[
    dominant_index
  ]
  
  max_expression <- apply(
    mat,
    2,
    max
  )
  
  df <- umap_df
  
  df$DominantGene <- dominant_gene
  
  df$MaxExpression <- max_expression
  
  df$DominantGene <- factor(
    df$DominantGene,
    levels=genes_available
  )
  
  colors_use <- ARGMAX_COLORS[
    seq_along(
      genes_available
    )
  ]
  
  names(
    colors_use
  ) <- genes_available
  
  p <- ggplot(
    df,
    aes(
      x=UMAP_1,
      y=UMAP_2,
      color=DominantGene
    )
  ) +
    
    geom_point(
      size=point_size,
      alpha=0.95
    ) +
    
    scale_color_manual(
      values=colors_use,
      drop=FALSE
    ) +
    
    coord_fixed() +
    
    labs(
      title=title,
      subtitle=paste(
        genes_available,
        collapse=", "
      ),
      x="UMAP_1",
      y="UMAP_2",
      color=NULL
    ) +
    
    theme_classic(
      base_size=14
    ) +
    
    theme(
      plot.title=element_text(
        face="bold",
        size=16
      ),
      plot.subtitle=element_text(
        size=10
      ),
      legend.position="right",
      legend.text=element_text(
        size=10
      )
    )
  
  list(
    plot=p,
    table=df,
    genes=genes_available
  )
}

# ============================================================
# 20. ARGMAX TOP 5 lncRNA
# ============================================================

message(
  "========== ARGMAX TOP 5 lncRNA =========="
)

lnc_argmax <- make_argmax_umap(
  genes=TOP_LNCRNA_AVAILABLE,
  title="Dominant gene (argmax): Top 5 lncRNAs"
)

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_lncRNA.png"
  ),
  lnc_argmax$plot,
  width=10,
  height=7,
  dpi=300,
  bg="white"
)

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_lncRNA.pdf"
  ),
  lnc_argmax$plot,
  width=10,
  height=7
)

write.csv(
  lnc_argmax$table,
  file.path(
    TABLE_DIR,
    "ARGMAX_TOP5_lncRNA_By_Spot.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 21. ARGMAX TOP 5 mRNA
# ============================================================

message(
  "========== ARGMAX TOP 5 mRNA =========="
)

mrna_argmax <- make_argmax_umap(
  genes=TOP_MRNA_AVAILABLE,
  title="Dominant gene (argmax): Top 5 mRNAs"
)

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_mRNA.png"
  ),
  mrna_argmax$plot,
  width=10,
  height=7,
  dpi=300,
  bg="white"
)

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_mRNA.pdf"
  ),
  mrna_argmax$plot,
  width=10,
  height=7
)

write.csv(
  mrna_argmax$table,
  file.path(
    TABLE_DIR,
    "ARGMAX_TOP5_mRNA_By_Spot.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 22. ARGMAX COMBINADO A + B
# ============================================================

p_argmax_combined <- (
  
  lnc_argmax$plot +
    labs(
      tag="A"
    )
  
) |
  (
    
    mrna_argmax$plot +
      labs(
        tag="B"
      )
    
  )

p_argmax_combined <- p_argmax_combined +
  plot_annotation(
    theme=theme(
      plot.tag=element_text(
        face="bold",
        size=24
      )
    )
  )

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_lncRNA_mRNA_Combined.png"
  ),
  p_argmax_combined,
  width=18,
  height=7,
  dpi=300,
  bg="white"
)

ggsave(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_lncRNA_mRNA_Combined.pdf"
  ),
  p_argmax_combined,
  width=18,
  height=7
)

# ============================================================
# 23. RESUMEN ARGMAX
# ============================================================

lnc_summary <- lnc_argmax$table |>
  count(
    DominantGene,
    name="Spots"
  ) |>
  mutate(
    Percent=100*Spots/sum(Spots),
    Panel="lncRNA"
  )

mrna_summary <- mrna_argmax$table |>
  count(
    DominantGene,
    name="Spots"
  ) |>
  mutate(
    Percent=100*Spots/sum(Spots),
    Panel="mRNA"
  )

argmax_summary <- bind_rows(
  lnc_summary,
  mrna_summary
)

write.csv(
  argmax_summary,
  file.path(
    TABLE_DIR,
    "ARGMAX_TOP5_Summary.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 24. PRINT FINAL
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "SCRIPT 06 COMPLETADO\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nTOP 5 lncRNA:\n"
)

print(
  TOP_LNCRNA_AVAILABLE
)

cat(
  "\nTOP 5 mRNA:\n"
)

print(
  TOP_MRNA_AVAILABLE
)

cat(
  "\nFIGURA AGRUPADA lncRNA:\n"
)

print(
  file.path(
    INDIVIDUAL_LNC_DIR,
    "UMAP_TOP5_lncRNA_Combined.png"
  )
)

cat(
  "\nFIGURA AGRUPADA mRNA:\n"
)

print(
  file.path(
    INDIVIDUAL_MRNA_DIR,
    "UMAP_TOP5_mRNA_Combined.png"
  )
)

cat(
  "\nARGMAX COMBINADO:\n"
)

print(
  file.path(
    ARGMAX_DIR,
    "UMAP_ARGMAX_TOP5_lncRNA_mRNA_Combined.png"
  )
)

cat(
  "\n============================================================\n"
)

gc()