# ============================================================
# SCRIPT 05
# HEALTHY vs LUMINAL B
# PSEUDOBULK DIFFERENTIAL EXPRESSION
# VERSION FINAL CORREGIDA
# log2FC = 1.5 | FDR = 0.10
# ============================================================

rm(list=ls())
gc()

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
  library(grid)
})

set.seed(1234)

# ============================================================
# 1. RUTAS
# ============================================================

BASE_DIR <- "/Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs/SCRIPT_LuminalB_Final"

HEALTHY_RDS <- "/Users/reginaduarterdz/Desktop/HBCA_samples_organized/HBCA_processed/hbca_10samples_no_harmony.rds"

LUMINAL_RDS <- file.path(
  BASE_DIR,
  "objects",
  "obj_spatial_complete.rds"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "05_Healthy_vs_LuminalB"
)

DE_ALL_DIR <- file.path(
  OUT_DIR,
  "01_Differential_Expression",
  "All_Genes"
)

DE_LNC_DIR <- file.path(
  OUT_DIR,
  "01_Differential_Expression",
  "lncRNAs"
)

VOLCANO_ALL_DIR <- file.path(
  OUT_DIR,
  "02_Volcano_Plots",
  "All_Genes"
)

VOLCANO_LNC_DIR <- file.path(
  OUT_DIR,
  "02_Volcano_Plots",
  "lncRNAs"
)

HEATMAP_MIXED_DIR <- file.path(
  OUT_DIR,
  "03_Heatmaps",
  "Mixed_mRNA_lncRNA"
)

HEATMAP_MRNA_DIR <- file.path(
  OUT_DIR,
  "03_Heatmaps",
  "mRNA"
)

HEATMAP_LNC_DIR <- file.path(
  OUT_DIR,
  "03_Heatmaps",
  "lncRNA"
)

TABLE_DIR <- file.path(
  OUT_DIR,
  "04_Tables"
)

DIRS <- c(
  OUT_DIR,
  DE_ALL_DIR,
  DE_LNC_DIR,
  VOLCANO_ALL_DIR,
  VOLCANO_LNC_DIR,
  HEATMAP_MIXED_DIR,
  HEATMAP_MRNA_DIR,
  HEATMAP_LNC_DIR,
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

HEALTHY_SELECTED <- c(
  "P79",
  "P67",
  "P35",
  "P82",
  "P65"
)

SHARED_CELL_TYPES <- c(
  "Basal-Myoepithelial Cell Of Mammary Gland",
  "Endothelial cell",
  "Fibroblast of Breast",
  "Luminal Epithelial Cell Of Mammary Gland",
  "Memory B Cell",
  "Myeloid cell"
)

MIN_SPOTS_PSEUDOBULK <- 10
MIN_PATIENTS_PER_GROUP <- 3

# ------------------------------------------------------------
# UMBRALES DE EXPRESION DIFERENCIAL
#
# Significativo si:
# FDR < 0.10
# Y
# |log2FC| >= 1.5
#
# En volcano:
# linea horizontal = -log10(0.10) = 1
# lineas verticales = -1.5 y +1.5
# ------------------------------------------------------------

FDR_THRESHOLD <- 0.10
LOG2FC_THRESHOLD <- 1.5

# ============================================================
# 3. COLORES
# ============================================================

CELLTYPE_COLORS <- c(
  "Basal-Myoepithelial Cell Of Mammary Gland"="#E41A1C",
  "Endothelial cell"="#DD1C77",
  "Fibroblast of Breast"="gold",
  "Luminal Epithelial Cell Of Mammary Gland"="darkorange",
  "Mature Nk T Cell"="springgreen4",
  "Memory B Cell"="#377EB8",
  "Myeloid cell"="#543005",
  "Plasmablast"="#984EA3"
)

CONDITION_COLORS <- c(
  "Healthy"="#4DAF4A",
  "LuminalB"="#984EA3"
)

COLOR_UP <- "#D73027"
COLOR_DOWN <- "#2166AC"
COLOR_NS <- "grey75"

COLOR_MRNA <- "#2E8B57"
COLOR_LNCRNA <- "#E67E22"

# ============================================================
# 4. IDENTIFICACION CONSERVADORA DE lncRNAs
# ============================================================

KNOWN_LNCRNAS <- c(
  "MALAT1",
  "NEAT1",
  "XIST",
  "H19",
  "PVT1",
  "GAS5",
  "DANCR",
  "NORAD",
  "MEG3",
  "TUG1",
  "HOTAIR",
  "HOTTIP",
  "MIAT",
  "FENDRR",
  "LINC-PINT",
  "CYTOR",
  "LUCAT1",
  "HAND2-AS1",
  "GATA3-AS1",
  "MAPKAPK5-AS1",
  "SCAMP1-AS1"
)

is_lncRNA <- function(x){
  
  grepl("^LINC[0-9]",x) |
    grepl("^SNHG[0-9]",x) |
    grepl("-AS[0-9]*$",x) |
    grepl("^AC[0-9]{3,}",x) |
    grepl("^AL[0-9]{3,}",x) |
    grepl("^AP[0-9]{3,}",x) |
    x %in% KNOWN_LNCRNAS
}

# ============================================================
# 5. CARGAR OBJETOS
# ============================================================

message("========== CARGANDO OBJETOS ==========")

healthy <- readRDS(
  HEALTHY_RDS
)

luminal <- readRDS(
  LUMINAL_RDS
)

cat(
  "\nHealthy:",
  nrow(healthy),
  "genes x",
  ncol(healthy),
  "spots\n"
)

cat(
  "Luminal B:",
  nrow(luminal),
  "genes x",
  ncol(luminal),
  "spots\n"
)

# ============================================================
# 6. METADATA HEALTHY
# ============================================================

healthy$cell_type_compare <- as.character(
  healthy$cell_type
)

healthy$patient_compare <- as.character(
  healthy$sample
)

healthy$condition_compare <- "Healthy"

healthy <- subset(
  healthy,
  subset=
    patient_compare %in% HEALTHY_SELECTED &
    cell_type_compare %in% SHARED_CELL_TYPES
)

# ============================================================
# 7. METADATA LUMINAL B
# ============================================================

if(!"spatial_cell_type" %in% colnames(luminal@meta.data)){
  stop("No existe spatial_cell_type en Luminal B.")
}

if(!"patient_id" %in% colnames(luminal@meta.data)){
  stop("No existe patient_id en Luminal B.")
}

luminal$cell_type_compare <- as.character(
  luminal$spatial_cell_type
)

luminal$patient_compare <- as.character(
  luminal$patient_id
)

luminal$condition_compare <- "LuminalB"

luminal <- subset(
  luminal,
  subset=
    cell_type_compare %in% SHARED_CELL_TYPES
)

# ============================================================
# 8. EXTRAER COUNTS
# ============================================================

message("========== EXTRAYENDO COUNTS ==========")

healthy_counts <- LayerData(
  healthy,
  assay="Spatial",
  layer="counts"
)

luminal_counts <- LayerData(
  luminal,
  assay="RNA",
  layer="counts"
)

healthy_meta <- healthy@meta.data[
  colnames(healthy_counts),
  ,
  drop=FALSE
]

luminal_meta <- luminal@meta.data[
  colnames(luminal_counts),
  ,
  drop=FALSE
]

# ============================================================
# 9. GENES COMPARTIDOS
# ============================================================

healthy_genes <- rownames(
  healthy_counts
)

healthy_genes <- healthy_genes[
  !grepl(
    "^ENSG",
    healthy_genes
  )
]

shared_genes <- sort(
  intersect(
    healthy_genes,
    rownames(luminal_counts)
  )
)

cat(
  "\nGenes compartidos:",
  length(shared_genes),
  "\n"
)

if(length(shared_genes)==0){
  stop("No se encontraron genes compartidos.")
}

write.csv(
  data.frame(
    gene=shared_genes
  ),
  file.path(
    TABLE_DIR,
    "Shared_Genes_Healthy_LuminalB.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 10. BIOTIPO
# ============================================================

gene_biotype <- ifelse(
  is_lncRNA(shared_genes),
  "lncRNA",
  "mRNA"
)

names(gene_biotype) <- shared_genes

cat(
  "mRNA:",
  sum(gene_biotype=="mRNA"),
  "\n"
)

cat(
  "lncRNA:",
  sum(gene_biotype=="lncRNA"),
  "\n"
)

# ============================================================
# 11. SPOTS POR PACIENTE Y TIPO CELULAR
# ============================================================

healthy_spots <- healthy_meta |>
  rownames_to_column("spot") |>
  count(
    patient_compare,
    cell_type_compare,
    name="n_spots"
  ) |>
  mutate(
    Condition="Healthy"
  ) |>
  rename(
    Patient=patient_compare,
    CellType=cell_type_compare
  )

luminal_spots <- luminal_meta |>
  rownames_to_column("spot") |>
  count(
    patient_compare,
    cell_type_compare,
    name="n_spots"
  ) |>
  mutate(
    Condition="LuminalB"
  ) |>
  rename(
    Patient=patient_compare,
    CellType=cell_type_compare
  )

spots_table <- bind_rows(
  healthy_spots,
  luminal_spots
) |>
  mutate(
    eligible=n_spots >= MIN_SPOTS_PSEUDOBULK
  )

write.csv(
  spots_table,
  file.path(
    TABLE_DIR,
    "Spots_By_Patient_CellType.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 12. ELEGIBILIDAD PARA PSEUDOBULK
# ============================================================

eligibility <- spots_table |>
  filter(
    eligible
  ) |>
  count(
    CellType,
    Condition,
    name="n_patients"
  )

eligibility_complete <- expand.grid(
  CellType=SHARED_CELL_TYPES,
  Condition=c(
    "Healthy",
    "LuminalB"
  ),
  stringsAsFactors=FALSE
) |>
  left_join(
    eligibility,
    by=c(
      "CellType",
      "Condition"
    )
  ) |>
  mutate(
    n_patients=ifelse(
      is.na(n_patients),
      0,
      n_patients
    )
  )

write.csv(
  eligibility_complete,
  file.path(
    TABLE_DIR,
    "Pseudobulk_Eligibility.csv"
  ),
  row.names=FALSE
)

print(
  eligibility_complete
)

valid_celltypes <- eligibility_complete |>
  group_by(
    CellType
  ) |>
  summarise(
    valid=all(
      n_patients >= MIN_PATIENTS_PER_GROUP
    ),
    .groups="drop"
  ) |>
  filter(
    valid
  ) |>
  pull(
    CellType
  )

cat(
  "\nCell types elegibles:\n"
)

print(
  valid_celltypes
)

if(length(valid_celltypes)==0){
  stop("No hay cell types elegibles.")
}

# ============================================================
# 13. FUNCION PSEUDOBULK POR PACIENTE
# ============================================================

aggregate_patient <- function(
    counts,
    meta,
    patient,
    celltype,
    genes
){
  
  cells <- rownames(meta)[
    meta$patient_compare==patient &
      meta$cell_type_compare==celltype
  ]
  
  cells <- intersect(
    cells,
    colnames(counts)
  )
  
  if(length(cells)==0){
    return(NULL)
  }
  
  Matrix::rowSums(
    counts[
      genes,
      cells,
      drop=FALSE
    ]
  )
}

# ============================================================
# 14. DE PSEUDOBULK
# ============================================================

all_de_list <- list()
heatmap_matrix_list <- list()
heatmap_meta_list <- list()
summary_list <- list()

for(ct in valid_celltypes){
  
  message(
    "\n========== ",
    ct,
    " =========="
  )
  
  healthy_patients <- spots_table |>
    filter(
      Condition=="Healthy",
      CellType==ct,
      eligible
    ) |>
    pull(
      Patient
    )
  
  luminal_patients <- spots_table |>
    filter(
      Condition=="LuminalB",
      CellType==ct,
      eligible
    ) |>
    pull(
      Patient
    )
  
  if(
    length(healthy_patients) < MIN_PATIENTS_PER_GROUP ||
    length(luminal_patients) < MIN_PATIENTS_PER_GROUP
  ){
    next
  }
  
  pb_list <- list()
  
  pb_meta <- data.frame(
    Sample=character(),
    Patient=character(),
    Condition=character(),
    CellType=character(),
    stringsAsFactors=FALSE
  )
  
  # --------------------------------------------------------
  # HEALTHY
  # --------------------------------------------------------
  
  for(p in healthy_patients){
    
    x <- aggregate_patient(
      counts=healthy_counts,
      meta=healthy_meta,
      patient=p,
      celltype=ct,
      genes=shared_genes
    )
    
    if(is.null(x)){
      next
    }
    
    sample_name <- paste(
      "Healthy",
      p,
      gsub(
        "[^A-Za-z0-9]",
        "_",
        ct
      ),
      sep="__"
    )
    
    pb_list[[sample_name]] <- x
    
    pb_meta <- rbind(
      pb_meta,
      data.frame(
        Sample=sample_name,
        Patient=p,
        Condition="Healthy",
        CellType=ct,
        stringsAsFactors=FALSE
      )
    )
  }
  
  # --------------------------------------------------------
  # LUMINAL B
  # --------------------------------------------------------
  
  for(p in luminal_patients){
    
    x <- aggregate_patient(
      counts=luminal_counts,
      meta=luminal_meta,
      patient=p,
      celltype=ct,
      genes=shared_genes
    )
    
    if(is.null(x)){
      next
    }
    
    sample_name <- paste(
      "LuminalB",
      p,
      gsub(
        "[^A-Za-z0-9]",
        "_",
        ct
      ),
      sep="__"
    )
    
    pb_list[[sample_name]] <- x
    
    pb_meta <- rbind(
      pb_meta,
      data.frame(
        Sample=sample_name,
        Patient=p,
        Condition="LuminalB",
        CellType=ct,
        stringsAsFactors=FALSE
      )
    )
  }
  
  if(length(pb_list)==0){
    next
  }
  
  pb_mat <- do.call(
    cbind,
    pb_list
  )
  
  rownames(pb_mat) <- shared_genes
  
  pb_meta <- pb_meta[
    match(
      colnames(pb_mat),
      pb_meta$Sample
    ),
    ,
    drop=FALSE
  ]
  
  rownames(pb_meta) <- pb_meta$Sample
  
  group <- factor(
    pb_meta$Condition,
    levels=c(
      "Healthy",
      "LuminalB"
    )
  )
  
  # --------------------------------------------------------
  # edgeR
  # --------------------------------------------------------
  
  y <- DGEList(
    counts=pb_mat,
    group=group
  )
  
  y <- calcNormFactors(
    y,
    method="TMM"
  )
  
  # --------------------------------------------------------
  # LOGCPM PARA HEATMAP
  # --------------------------------------------------------
  
  logcpm_all <- cpm(
    y,
    log=TRUE,
    prior.count=2
  )
  
  heatmap_matrix_list[[ct]] <- logcpm_all
  
  hm_meta <- pb_meta[
    ,
    c(
      "Patient",
      "Condition",
      "CellType"
    ),
    drop=FALSE
  ]
  
  rownames(hm_meta) <- pb_meta$Sample
  
  heatmap_meta_list[[ct]] <- hm_meta
  
  # --------------------------------------------------------
  # FILTRAR GENES PARA DE
  # --------------------------------------------------------
  
  keep <- filterByExpr(
    y,
    group=group
  )
  
  y_de <- y[
    keep,
    ,
    keep.lib.sizes=FALSE
  ]
  
  y_de <- calcNormFactors(
    y_de,
    method="TMM"
  )
  
  design <- model.matrix(
    ~group
  )
  
  y_de <- estimateDisp(
    y_de,
    design
  )
  
  fit <- glmQLFit(
    y_de,
    design,
    robust=TRUE
  )
  
  qlf <- glmQLFTest(
    fit,
    coef=2
  )
  
  de <- topTags(
    qlf,
    n=Inf,
    sort.by="PValue"
  )$table
  
  de$gene <- rownames(
    de
  )
  
  de$CellType <- ct
  
  de$biotype <- ifelse(
    is_lncRNA(de$gene),
    "lncRNA",
    "mRNA"
  )
  
  # --------------------------------------------------------
  # SIGNIFICANCIA:
  # FDR < 0.10
  # |log2FC| >= 1.5
  # --------------------------------------------------------
  
  de$status <- case_when(
    
    de$FDR < FDR_THRESHOLD &
      de$logFC >= LOG2FC_THRESHOLD ~ "UP",
    
    de$FDR < FDR_THRESHOLD &
      de$logFC <= -LOG2FC_THRESHOLD ~ "DOWN",
    
    TRUE ~ "NS"
  )
  
  de$significant <- de$status!="NS"
  
  de <- de |>
    select(
      CellType,
      gene,
      biotype,
      logFC,
      logCPM,
      F,
      PValue,
      FDR,
      status,
      significant
    )
  
  all_de_list[[ct]] <- de
  
  # --------------------------------------------------------
  # ARCHIVOS DE
  # --------------------------------------------------------
  
  safe_ct <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    ct
  )
  
  write.csv(
    de,
    file.path(
      DE_ALL_DIR,
      paste0(
        safe_ct,
        "_ALL_Genes.csv"
      )
    ),
    row.names=FALSE
  )
  
  write.csv(
    de |>
      filter(
        significant
      ),
    file.path(
      DE_ALL_DIR,
      paste0(
        safe_ct,
        "_SIGNIFICANT_Genes.csv"
      )
    ),
    row.names=FALSE
  )
  
  de_lnc <- de |>
    filter(
      biotype=="lncRNA"
    )
  
  write.csv(
    de_lnc,
    file.path(
      DE_LNC_DIR,
      paste0(
        safe_ct,
        "_ALL_lncRNAs.csv"
      )
    ),
    row.names=FALSE
  )
  
  write.csv(
    de_lnc |>
      filter(
        significant
      ),
    file.path(
      DE_LNC_DIR,
      paste0(
        safe_ct,
        "_SIGNIFICANT_lncRNAs.csv"
      )
    ),
    row.names=FALSE
  )
  
  summary_list[[ct]] <- data.frame(
    CellType=ct,
    Healthy_patients=sum(
      group=="Healthy"
    ),
    LuminalB_patients=sum(
      group=="LuminalB"
    ),
    Genes_tested=nrow(de),
    Significant=sum(
      de$significant
    ),
    UP=sum(
      de$status=="UP"
    ),
    DOWN=sum(
      de$status=="DOWN"
    ),
    Significant_mRNA=sum(
      de$significant &
        de$biotype=="mRNA"
    ),
    Significant_lncRNA=sum(
      de$significant &
        de$biotype=="lncRNA"
    ),
    stringsAsFactors=FALSE
  )
}

# ============================================================
# 15. COMBINAR RESULTADOS DE
# ============================================================

all_de <- bind_rows(
  all_de_list
)

de_summary <- bind_rows(
  summary_list
)

write.csv(
  all_de,
  file.path(
    TABLE_DIR,
    "ALL_CellTypes_DE_LuminalB_vs_Healthy.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_de |>
    filter(
      significant
    ),
  file.path(
    TABLE_DIR,
    "ALL_CellTypes_DE_SIGNIFICANT.csv"
  ),
  row.names=FALSE
)

write.csv(
  de_summary,
  file.path(
    TABLE_DIR,
    "DE_Analysis_Summary.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 16. PIE UP vs DOWN
# ============================================================

make_direction_pie <- function(df){
  
  pie_df <- data.frame(
    Category=c(
      "UP",
      "DOWN"
    ),
    n=c(
      sum(df$status=="UP"),
      sum(df$status=="DOWN")
    )
  )
  
  pie_df <- pie_df |>
    filter(
      n>0
    )
  
  pie_df$label <- paste0(
    pie_df$Category,
    "\n",
    pie_df$n
  )
  
  ggplot(
    pie_df,
    aes(
      x="",
      y=n,
      fill=Category
    )
  ) +
    geom_col(
      width=1,
      color="white"
    ) +
    coord_polar(
      theta="y"
    ) +
    geom_text(
      aes(
        label=label
      ),
      position=position_stack(
        vjust=0.5
      ),
      size=4,
      fontface="bold"
    ) +
    scale_fill_manual(
      values=c(
        "UP"=COLOR_UP,
        "DOWN"=COLOR_DOWN
      )
    ) +
    labs(
      title=paste0(
        "Significant DE\nn=",
        sum(pie_df$n)
      )
    ) +
    theme_void() +
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=11
      ),
      legend.position="none"
    )
}

# ============================================================
# 17. PIE mRNA DE vs lncRNA DE
# ============================================================

make_biotype_pie <- function(df){
  
  sig <- df |>
    filter(
      significant
    )
  
  pie_df <- data.frame(
    Category=c(
      "mRNA DE",
      "lncRNA DE"
    ),
    n=c(
      sum(sig$biotype=="mRNA"),
      sum(sig$biotype=="lncRNA")
    )
  )
  
  pie_df <- pie_df |>
    filter(
      n>0
    )
  
  pie_df$label <- paste0(
    pie_df$Category,
    "\n",
    pie_df$n
  )
  
  ggplot(
    pie_df,
    aes(
      x="",
      y=n,
      fill=Category
    )
  ) +
    geom_col(
      width=1,
      color="white"
    ) +
    coord_polar(
      theta="y"
    ) +
    geom_text(
      aes(
        label=label
      ),
      position=position_stack(
        vjust=0.5
      ),
      size=3.8,
      fontface="bold"
    ) +
    scale_fill_manual(
      values=c(
        "mRNA DE"=COLOR_MRNA,
        "lncRNA DE"=COLOR_LNCRNA
      )
    ) +
    labs(
      title="DE biotypes"
    ) +
    theme_void() +
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=11
      ),
      legend.position="none"
    )
}

# ============================================================
# 18. VOLCANO TODOS LOS GENES
#
# ROJO = UP
# AZUL = DOWN
# GRIS = NS
# lncRNA DE = DIAMANTE NARANJA
#
# ETIQUETAS:
# 1. TOP 10 SIGNIFICATIVOS ORIGINALES
# 2. TODOS LOS lncRNA SIGNIFICATIVOS
# ============================================================

make_allgene_volcano <- function(
    df,
    celltype
){
  
  df <- df |>
    mutate(
      neglog10FDR=-log10(
        pmax(
          FDR,
          1e-300
        )
      )
    )
  
  # --------------------------------------------------------
  # TOP 10 SIGNIFICATIVOS ORIGINALES
  # --------------------------------------------------------
  
  labels_top10 <- df |>
    filter(
      significant
    ) |>
    arrange(
      FDR,
      desc(abs(logFC))
    ) |>
    slice_head(
      n=10
    )
  
  # --------------------------------------------------------
  # TODOS LOS lncRNA SIGNIFICATIVOS
  # --------------------------------------------------------
  
  labels_lnc <- df |>
    filter(
      significant,
      biotype=="lncRNA"
    )
  
  # --------------------------------------------------------
  # COMBINAR SIN DUPLICAR
  # --------------------------------------------------------
  
  labels_df <- bind_rows(
    labels_top10,
    labels_lnc
  ) |>
    distinct(
      gene,
      .keep_all=TRUE
    )
  
  p_volcano <- ggplot(
    df,
    aes(
      x=logFC,
      y=neglog10FDR
    )
  ) +
    
    geom_point(
      aes(
        color=status
      ),
      size=1.5,
      alpha=0.75
    ) +
    
    # ------------------------------------------------------
  # DIAMANTES NARANJA PARA lncRNA DE
  # ------------------------------------------------------
  
  geom_point(
    data=df |>
      filter(
        significant,
        biotype=="lncRNA"
      ),
    aes(
      shape="lncRNA DE"
    ),
    fill=COLOR_LNCRNA,
    color="black",
    size=3.2,
    stroke=0.45
  ) +
    
    # ------------------------------------------------------
  # LINEAS log2FC = +/- 1.5
  # ------------------------------------------------------
  
  geom_vline(
    xintercept=c(
      -LOG2FC_THRESHOLD,
      LOG2FC_THRESHOLD
    ),
    linetype="dashed",
    linewidth=0.5
  ) +
    
    # ------------------------------------------------------
  # FDR = 0.10
  # EN EL EJE Y APARECE EN 1
  # ------------------------------------------------------
  
  geom_hline(
    yintercept=-log10(
      FDR_THRESHOLD
    ),
    linetype="dashed",
    linewidth=0.5
  ) +
    
    # ------------------------------------------------------
  # TOP 10 + TODOS LOS lncRNA SIGNIFICATIVOS
  # ------------------------------------------------------
  
  geom_text_repel(
    data=labels_df,
    aes(
      label=gene
    ),
    size=3.2,
    max.overlaps=Inf,
    box.padding=0.4,
    point.padding=0.25,
    segment.size=0.3,
    min.segment.length=0
  ) +
    
    scale_color_manual(
      values=c(
        "UP"=COLOR_UP,
        "DOWN"=COLOR_DOWN,
        "NS"=COLOR_NS
      ),
      breaks=c(
        "UP",
        "DOWN",
        "NS"
      ),
      name="DE status"
    ) +
    
    scale_shape_manual(
      values=c(
        "lncRNA DE"=23
      ),
      name="Biotype"
    ) +
    
    guides(
      color=guide_legend(
        order=1
      ),
      shape=guide_legend(
        order=2,
        override.aes=list(
          fill=COLOR_LNCRNA,
          color="black",
          size=4
        )
      )
    ) +
    
    labs(
      title=celltype,
      subtitle="Luminal B vs Healthy | Positive log2FC = higher in Luminal B",
      x="log2FC (Luminal B - Healthy)",
      y="-log10(FDR)"
    ) +
    
    theme_classic(
      base_size=13
    ) +
    
    theme(
      plot.title=element_text(
        face="bold",
        size=15
      ),
      plot.subtitle=element_text(
        size=11
      ),
      legend.position="right"
    )
  
  p_direction <- make_direction_pie(
    df
  )
  
  p_biotype <- make_biotype_pie(
    df
  )
  
  p_volcano |
    (
      p_direction /
        p_biotype
    ) +
    plot_layout(
      widths=c(
        4.7,
        1.3
      )
    )
}

# ============================================================
# 19. VOLCANO SOLO lncRNA
# ============================================================

make_lnc_volcano <- function(
    df,
    celltype
){
  
  df <- df |>
    filter(
      biotype=="lncRNA"
    ) |>
    mutate(
      neglog10FDR=-log10(
        pmax(
          FDR,
          1e-300
        )
      )
    )
  
  labels_df <- df |>
    filter(
      significant
    ) |>
    arrange(
      FDR,
      desc(abs(logFC))
    ) |>
    slice_head(
      n=12
    )
  
  p_volcano <- ggplot(
    df,
    aes(
      x=logFC,
      y=neglog10FDR
    )
  ) +
    
    geom_point(
      aes(
        color=status
      ),
      size=2,
      alpha=0.8
    ) +
    
    geom_vline(
      xintercept=c(
        -LOG2FC_THRESHOLD,
        LOG2FC_THRESHOLD
      ),
      linetype="dashed",
      linewidth=0.5
    ) +
    
    geom_hline(
      yintercept=-log10(
        FDR_THRESHOLD
      ),
      linetype="dashed",
      linewidth=0.5
    ) +
    
    geom_text_repel(
      data=labels_df,
      aes(
        label=gene
      ),
      size=3.2,
      max.overlaps=20,
      box.padding=0.4,
      point.padding=0.25,
      segment.size=0.3
    ) +
    
    scale_color_manual(
      values=c(
        "UP"=COLOR_UP,
        "DOWN"=COLOR_DOWN,
        "NS"=COLOR_NS
      ),
      breaks=c(
        "UP",
        "DOWN",
        "NS"
      )
    ) +
    
    labs(
      title=paste0(
        celltype,
        " | lncRNAs"
      ),
      subtitle="Luminal B vs Healthy | Positive log2FC = higher in Luminal B",
      x="log2FC (Luminal B - Healthy)",
      y="-log10(FDR)",
      color="DE status"
    ) +
    
    theme_classic(
      base_size=13
    ) +
    
    theme(
      plot.title=element_text(
        face="bold",
        size=15
      ),
      legend.position="right"
    )
  
  p_direction <- make_direction_pie(
    df
  )
  
  p_volcano |
    p_direction +
    plot_layout(
      widths=c(
        4.8,
        1.2
      )
    )
}

# ============================================================
# 20. GENERAR VOLCANO PLOTS
# ============================================================

message("========== GENERANDO VOLCANO PLOTS ==========")

for(ct in unique(all_de$CellType)){
  
  message(
    "Volcano: ",
    ct
  )
  
  df_ct <- all_de |>
    filter(
      CellType==ct
    )
  
  safe_ct <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    ct
  )
  
  # --------------------------------------------------------
  # TODOS LOS GENES
  # --------------------------------------------------------
  
  p_all <- make_allgene_volcano(
    df=df_ct,
    celltype=ct
  )
  
  ggsave(
    file.path(
      VOLCANO_ALL_DIR,
      paste0(
        safe_ct,
        "_Volcano_AllGenes.png"
      )
    ),
    p_all,
    width=15,
    height=8,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    file.path(
      VOLCANO_ALL_DIR,
      paste0(
        safe_ct,
        "_Volcano_AllGenes.pdf"
      )
    ),
    p_all,
    width=15,
    height=8
  )
  
  # --------------------------------------------------------
  # SOLO lncRNAs
  # --------------------------------------------------------
  
  p_lnc <- make_lnc_volcano(
    df=df_ct,
    celltype=ct
  )
  
  ggsave(
    file.path(
      VOLCANO_LNC_DIR,
      paste0(
        safe_ct,
        "_Volcano_lncRNA.png"
      )
    ),
    p_lnc,
    width=13,
    height=7,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    file.path(
      VOLCANO_LNC_DIR,
      paste0(
        safe_ct,
        "_Volcano_lncRNA.pdf"
      )
    ),
    p_lnc,
    width=13,
    height=7
  )
  
  rm(
    p_all,
    p_lnc
  )
  
  gc()
}

# ============================================================
# 21. MATRIZ GLOBAL PARA HEATMAPS
# CORREGIDO PARA EVITAR:
# subscript out of bounds
# ============================================================

message("========== PREPARANDO HEATMAPS ==========")

heatmap_matrix <- do.call(
  cbind,
  heatmap_matrix_list
)

heatmap_meta <- do.call(
  rbind,
  unname(
    heatmap_meta_list
  )
)

cat(
  "\nColumnas heatmap_matrix:",
  ncol(heatmap_matrix),
  "\n"
)

cat(
  "Filas heatmap_meta:",
  nrow(heatmap_meta),
  "\n"
)

missing_meta <- setdiff(
  colnames(heatmap_matrix),
  rownames(heatmap_meta)
)

missing_matrix <- setdiff(
  rownames(heatmap_meta),
  colnames(heatmap_matrix)
)

cat(
  "Muestras en matriz sin metadata:",
  length(missing_meta),
  "\n"
)

cat(
  "Muestras en metadata sin matriz:",
  length(missing_matrix),
  "\n"
)

if(length(missing_meta)>0){
  
  print(
    missing_meta
  )
  
  stop(
    "Hay columnas de heatmap_matrix sin metadata correspondiente."
  )
}

if(length(missing_matrix)>0){
  
  print(
    missing_matrix
  )
  
  stop(
    "Hay filas de heatmap_meta sin columna correspondiente en heatmap_matrix."
  )
}

heatmap_meta <- heatmap_meta[
  colnames(heatmap_matrix),
  ,
  drop=FALSE
]

if(
  !identical(
    colnames(heatmap_matrix),
    rownames(heatmap_meta)
  )
){
  stop(
    "heatmap_matrix y heatmap_meta no estan alineados."
  )
}

cat(
  "Heatmap matrix y metadata correctamente alineados.\n"
)

# ============================================================
# 22. RANKING GLOBAL DE GENES
# ============================================================

gene_ranking <- all_de |>
  group_by(
    gene,
    biotype
  ) |>
  summarise(
    significant_any=any(
      significant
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
  arrange(
    desc(significant_any),
    min_FDR,
    desc(max_abs_logFC)
  )

# ------------------------------------------------------------
# TOP 25 mRNA
# ------------------------------------------------------------

top_mrna_25 <- gene_ranking |>
  filter(
    biotype=="mRNA"
  ) |>
  slice_head(
    n=25
  ) |>
  pull(
    gene
  )

# ------------------------------------------------------------
# TOP 25 lncRNA
# ------------------------------------------------------------

top_lnc_25 <- gene_ranking |>
  filter(
    biotype=="lncRNA"
  ) |>
  slice_head(
    n=25
  ) |>
  pull(
    gene
  )

top_mixed <- c(
  top_mrna_25,
  top_lnc_25
)

# ------------------------------------------------------------
# TOP 50 mRNA
# ------------------------------------------------------------

top_mrna <- gene_ranking |>
  filter(
    biotype=="mRNA"
  ) |>
  slice_head(
    n=50
  ) |>
  pull(
    gene
  )

# ------------------------------------------------------------
# TOP 50 lncRNA
# ------------------------------------------------------------

top_lnc <- gene_ranking |>
  filter(
    biotype=="lncRNA"
  ) |>
  slice_head(
    n=50
  ) |>
  pull(
    gene
  )

# ============================================================
# 23. GUARDAR LISTAS DE GENES DE HEATMAP
# ============================================================

write.csv(
  data.frame(
    gene=top_mixed,
    biotype=ifelse(
      is_lncRNA(top_mixed),
      "lncRNA",
      "mRNA"
    )
  ),
  file.path(
    TABLE_DIR,
    "Heatmap_Top25mRNA_Top25lncRNA_Genes.csv"
  ),
  row.names=FALSE
)

write.csv(
  data.frame(
    gene=top_mrna
  ),
  file.path(
    TABLE_DIR,
    "Heatmap_Top50_mRNA_Genes.csv"
  ),
  row.names=FALSE
)

write.csv(
  data.frame(
    gene=top_lnc
  ),
  file.path(
    TABLE_DIR,
    "Heatmap_Top50_lncRNA_Genes.csv"
  ),
  row.names=FALSE
)

# ============================================================
# 24. FUNCION HEATMAP FINAL
#
# HEALTHY = IZQUIERDA
# LUMINAL B = DERECHA
#
# SIN LINEA DIVISORIA
# ============================================================

make_heatmap <- function(
    genes,
    filename_png,
    filename_pdf,
    title,
    mixed=FALSE
){
  
  genes <- intersect(
    genes,
    rownames(heatmap_matrix)
  )
  
  if(length(genes)==0){
    
    warning(
      "No hay genes disponibles para: ",
      title
    )
    
    return(
      invisible(NULL)
    )
  }
  
  mat <- heatmap_matrix[
    genes,
    ,
    drop=FALSE
  ]
  
  missing_now <- setdiff(
    colnames(mat),
    rownames(heatmap_meta)
  )
  
  if(length(missing_now)>0){
    
    print(
      missing_now
    )
    
    stop(
      "Hay columnas del heatmap sin metadata."
    )
  }
  
  meta_ord <- heatmap_meta[
    colnames(mat),
    ,
    drop=FALSE
  ]
  
  meta_ord$Condition <- factor(
    as.character(
      meta_ord$Condition
    ),
    levels=c(
      "Healthy",
      "LuminalB"
    )
  )
  
  meta_ord$CellType <- factor(
    as.character(
      meta_ord$CellType
    ),
    levels=SHARED_CELL_TYPES
  )
  
  ord <- order(
    meta_ord$Condition,
    meta_ord$CellType,
    meta_ord$Patient
  )
  
  meta_ord <- meta_ord[
    ord,
    ,
    drop=FALSE
  ]
  
  if(
    !all(
      rownames(meta_ord) %in%
      colnames(mat)
    )
  ){
    stop(
      "Los rownames de meta_ord no coinciden con las columnas de mat."
    )
  }
  
  mat <- mat[
    ,
    rownames(meta_ord),
    drop=FALSE
  ]
  
  if(
    !identical(
      colnames(mat),
      rownames(meta_ord)
    )
  ){
    stop(
      "La matriz y metadata quedaron desalineados."
    )
  }
  
  # --------------------------------------------------------
  # Z-SCORE POR GEN
  # --------------------------------------------------------
  
  mat_z <- t(
    scale(
      t(mat)
    )
  )
  
  mat_z[
    !is.finite(mat_z)
  ] <- 0
  
  mat_z[
    mat_z > 2.5
  ] <- 2.5
  
  mat_z[
    mat_z < -2.5
  ] <- -2.5
  
  # --------------------------------------------------------
  # ANOTACIONES DE COLUMNAS
  # --------------------------------------------------------
  
  annotation_col <- data.frame(
    CellType=meta_ord$CellType,
    Condition=meta_ord$Condition
  )
  
  rownames(annotation_col) <- rownames(
    meta_ord
  )
  
  # --------------------------------------------------------
  # ANOTACIONES DE FILAS
  # --------------------------------------------------------
  
  annotation_row <- NULL
  
  annotation_colors <- list(
    CellType=CELLTYPE_COLORS[
      SHARED_CELL_TYPES
    ],
    Condition=CONDITION_COLORS
  )
  
  if(mixed){
    
    annotation_row <- data.frame(
      Biotype=ifelse(
        is_lncRNA(genes),
        "lncRNA",
        "mRNA"
      )
    )
    
    rownames(annotation_row) <- genes
    
    annotation_colors$Biotype <- c(
      "mRNA"=COLOR_MRNA,
      "lncRNA"=COLOR_LNCRNA
    )
  }
  
  # --------------------------------------------------------
  # GAPS ENTRE TIPOS CELULARES
  # --------------------------------------------------------
  
  group_id <- paste(
    as.character(
      meta_ord$Condition
    ),
    as.character(
      meta_ord$CellType
    ),
    sep="__"
  )
  
  if(length(group_id)>1){
    
    gaps_col <- which(
      group_id[-1] !=
        group_id[-length(group_id)]
    )
    
  } else {
    
    gaps_col <- NULL
  }
  
  # --------------------------------------------------------
  # POSICION DE TITULOS
  # --------------------------------------------------------
  
  n_total <- ncol(
    mat_z
  )
  
  n_healthy <- sum(
    meta_ord$Condition=="Healthy"
  )
  
  healthy_mid <- (
    n_healthy / 2
  ) / n_total
  
  luminal_mid <- (
    n_healthy +
      (
        n_total -
          n_healthy
      ) / 2
  ) / n_total
  
  # --------------------------------------------------------
  # DIBUJAR
  # --------------------------------------------------------
  
  draw_heatmap <- function(){
    
    ph <- pheatmap::pheatmap(
      mat_z,
      
      color=colorRampPalette(
        c(
          "#2166AC",
          "white",
          "#B2182B"
        )
      )(101),
      
      breaks=seq(
        -2.5,
        2.5,
        length.out=102
      ),
      
      cluster_rows=TRUE,
      cluster_cols=FALSE,
      
      annotation_col=annotation_col,
      annotation_row=annotation_row,
      annotation_colors=annotation_colors,
      
      gaps_col=gaps_col,
      
      show_colnames=FALSE,
      
      fontsize_row=8,
      
      border_color=NA,
      
      main=title,
      
      silent=TRUE
    )
    
    grid.newpage()
    
    pushViewport(
      viewport(
        y=0.47,
        height=0.88
      )
    )
    
    grid.draw(
      ph$gtable
    )
    
    popViewport()
    
    grid.text(
      "HEALTHY",
      x=unit(
        healthy_mid,
        "npc"
      ),
      y=unit(
        0.985,
        "npc"
      ),
      gp=gpar(
        fontsize=17,
        fontface="bold"
      )
    )
    
    grid.text(
      "LUMINAL B",
      x=unit(
        luminal_mid,
        "npc"
      ),
      y=unit(
        0.985,
        "npc"
      ),
      gp=gpar(
        fontsize=17,
        fontface="bold"
      )
    )
  }
  
  # --------------------------------------------------------
  # PNG
  # --------------------------------------------------------
  
  png(
    filename_png,
    width=5000,
    height=3500,
    res=300
  )
  
  draw_heatmap()
  
  dev.off()
  
  # --------------------------------------------------------
  # PDF
  # --------------------------------------------------------
  
  pdf(
    filename_pdf,
    width=18,
    height=13
  )
  
  draw_heatmap()
  
  dev.off()
  
  cat(
    "\nGuardado:\n",
    filename_png,
    "\n"
  )
}

# ============================================================
# 25. HEATMAP 1
# TOP 25 mRNA + TOP 25 lncRNA
# ============================================================

message(
  "========== HEATMAP MIXED =========="
)

make_heatmap(
  genes=top_mixed,
  filename_png=file.path(
    HEATMAP_MIXED_DIR,
    "Heatmap_Top25mRNA_Top25lncRNA.png"
  ),
  filename_pdf=file.path(
    HEATMAP_MIXED_DIR,
    "Heatmap_Top25mRNA_Top25lncRNA.pdf"
  ),
  title="Healthy vs Luminal B | Top 25 mRNA + Top 25 lncRNA",
  mixed=TRUE
)
# ============================================================
# 25.1 DOTPLOT SANAS VS LUMINALES TOP MARKERS
# ============================================================
# TOP 25 mRNA + TOP 25 lncRNA
#
# LUMINAL B = IZQUIERDA
# HEALTHY = DERECHA
#
# TAMANO DEL PUNTO = % SPOTS EXPRESANDO
# COLOR DEL PUNTO = EXPRESION PROMEDIO Z-SCORE
#
# ANOTACIONES:
# mRNA = SALMON
# lncRNA = MAGENTA
# Luminal B = AMARILLO/VERDE
# Healthy = CYAN
# ============================================================

message(
  "========== DOTPLOT TOP 25 mRNA + TOP 25 lncRNA =========="
)

# ============================================================
# DIRECTORIO
# ============================================================

DOTPLOT_DIR <- file.path(
  OUT_DIR,
  "05_DotPlots"
)

dir.create(
  DOTPLOT_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

# ============================================================
# COLORES ESPECIFICOS DEL DOTPLOT
# ============================================================

DOT_BIOTYPE_COLORS <- c(
  "mRNA"="#F8766D",
  "lncRNA"="#E76BF3"
)

DOT_CONDITION_COLORS <- c(
  "LuminalB"="#B79F00",
  "Healthy"="#00BFC4"
)

# ============================================================
# GENES
# EXACTAMENTE LOS MISMOS DEL HEATMAP MIXED
# ============================================================

dot_genes <- intersect(
  top_mixed,
  shared_genes
)

if(length(dot_genes)==0){
  stop(
    "No hay genes disponibles para el DotPlot."
  )
}

cat(
  "\nGenes incluidos en DotPlot:",
  length(dot_genes),
  "\n"
)

cat(
  "mRNA:",
  sum(!is_lncRNA(dot_genes)),
  "\n"
)

cat(
  "lncRNA:",
  sum(is_lncRNA(dot_genes)),
  "\n"
)

# ============================================================
# EXPRESION NORMALIZADA
# ============================================================

healthy_data <- LayerData(
  healthy,
  assay="Spatial",
  layer="data"
)

luminal_data <- LayerData(
  luminal,
  assay="RNA",
  layer="data"
)

# ============================================================
# ALINEAR SPOTS
# ============================================================

healthy_cells <- intersect(
  colnames(healthy_data),
  rownames(healthy_meta)
)

luminal_cells <- intersect(
  colnames(luminal_data),
  rownames(luminal_meta)
)

healthy_data <- healthy_data[
  dot_genes,
  healthy_cells,
  drop=FALSE
]

healthy_counts_dot <- healthy_counts[
  dot_genes,
  healthy_cells,
  drop=FALSE
]

healthy_meta_dot <- healthy_meta[
  healthy_cells,
  ,
  drop=FALSE
]

luminal_data <- luminal_data[
  dot_genes,
  luminal_cells,
  drop=FALSE
]

luminal_counts_dot <- luminal_counts[
  dot_genes,
  luminal_cells,
  drop=FALSE
]

luminal_meta_dot <- luminal_meta[
  luminal_cells,
  ,
  drop=FALSE
]

# ============================================================
# FUNCION PARA CALCULAR DATOS DEL DOTPLOT
# ============================================================

calculate_dotplot <- function(
    data_mat,
    counts_mat,
    meta,
    condition
){
  
  output <- list()
  k <- 1
  
  for(ct in SHARED_CELL_TYPES){
    
    cells <- rownames(meta)[
      meta$cell_type_compare==ct
    ]
    
    cells <- intersect(
      cells,
      colnames(data_mat)
    )
    
    if(length(cells)==0){
      next
    }
    
    # --------------------------------------------------------
    # EXPRESION PROMEDIO NORMALIZADA
    # --------------------------------------------------------
    
    avg_expression <- Matrix::rowMeans(
      data_mat[
        dot_genes,
        cells,
        drop=FALSE
      ]
    )
    
    # --------------------------------------------------------
    # % SPOTS CON EXPRESION > 0
    # --------------------------------------------------------
    
    percent_positive <- 100 *
      Matrix::rowMeans(
        counts_mat[
          dot_genes,
          cells,
          drop=FALSE
        ] > 0
      )
    
    output[[k]] <- data.frame(
      gene=dot_genes,
      CellType=ct,
      Condition=condition,
      AvgExpression=as.numeric(
        avg_expression
      ),
      PercentPositive=as.numeric(
        percent_positive
      ),
      stringsAsFactors=FALSE
    )
    
    k <- k + 1
  }
  
  bind_rows(
    output
  )
}

# ============================================================
# HEALTHY
# ============================================================

dot_healthy <- calculate_dotplot(
  data_mat=healthy_data,
  counts_mat=healthy_counts_dot,
  meta=healthy_meta_dot,
  condition="Healthy"
)

# ============================================================
# LUMINAL B
# ============================================================

dot_luminal <- calculate_dotplot(
  data_mat=luminal_data,
  counts_mat=luminal_counts_dot,
  meta=luminal_meta_dot,
  condition="LuminalB"
)

# ============================================================
# COMBINAR
# ============================================================

dot_df <- bind_rows(
  dot_luminal,
  dot_healthy
)

# ============================================================
# BIOTIPO
# ============================================================

dot_df$Biotype <- ifelse(
  is_lncRNA(dot_df$gene),
  "lncRNA",
  "mRNA"
)

# ============================================================
# Z-SCORE DE EXPRESION PROMEDIO POR GEN
#
# CADA GEN SE ESCALA ENTRE TODAS LAS COMBINACIONES:
# CONDITION x CELL TYPE
# ============================================================

dot_df <- dot_df |>
  group_by(
    gene
  ) |>
  mutate(
    AvgExpressionZ=as.numeric(
      scale(
        AvgExpression
      )
    )
  ) |>
  ungroup()

dot_df$AvgExpressionZ[
  !is.finite(
    dot_df$AvgExpressionZ
  )
] <- 0

# ------------------------------------------------------------
# LIMITAR Z-SCORE PARA VISUALIZACION
# ------------------------------------------------------------

dot_df$AvgExpressionZ[
  dot_df$AvgExpressionZ > 2.5
] <- 2.5

dot_df$AvgExpressionZ[
  dot_df$AvgExpressionZ < -2.5
] <- -2.5

# ============================================================
# ORDEN DE CONDICIONES
#
# LUMINAL B = IZQUIERDA
# HEALTHY = DERECHA
# ============================================================

dot_df$Condition <- factor(
  dot_df$Condition,
  levels=c(
    "LuminalB",
    "Healthy"
  )
)

# ============================================================
# ORDEN DE TIPOS CELULARES
# ============================================================

dot_df$CellType <- factor(
  dot_df$CellType,
  levels=SHARED_CELL_TYPES
)

# ============================================================
# ORDEN DE GENES
#
# 25 mRNA ARRIBA
# 25 lncRNA ABAJO
# ============================================================

dot_df$gene <- factor(
  dot_df$gene,
  levels=rev(
    dot_genes
  )
)

# ============================================================
# GUARDAR DATOS DEL DOTPLOT
# ============================================================

write.csv(
  dot_df,
  file.path(
    DOTPLOT_DIR,
    "DotPlot_Top25mRNA_Top25lncRNA_Data.csv"
  ),
  row.names=FALSE
)

# ============================================================
# NOMBRES CORTOS DE TIPOS CELULARES
# SOLO PARA VISUALIZACION
# ============================================================

CELLTYPE_LABELS_DOT <- c(
  "Basal-Myoepithelial Cell Of Mammary Gland"=
    "Basal-Myoepithelial",
  
  "Endothelial cell"=
    "Endothelial",
  
  "Fibroblast of Breast"=
    "Fibroblast",
  
  "Luminal Epithelial Cell Of Mammary Gland"=
    "Luminal Epithelial",
  
  "Memory B Cell"=
    "Memory B",
  
  "Myeloid cell"=
    "Myeloid"
)

# ============================================================
# ANOTACION VERTICAL DE BIOTIPO
#
# SIMILAR AL HEATMAP:
# SALMON = mRNA
# MAGENTA = lncRNA
# ============================================================

biotype_df <- dot_df |>
  select(
    gene,
    Biotype
  ) |>
  distinct()

biotype_df$gene <- factor(
  biotype_df$gene,
  levels=levels(
    dot_df$gene
  )
)

biotype_df$Biotype <- factor(
  biotype_df$Biotype,
  levels=c(
    "mRNA",
    "lncRNA"
  )
)

p_biotype <- ggplot(
  biotype_df,
  aes(
    x=1,
    y=gene,
    fill=Biotype
  )
) +
  geom_tile(
    width=0.95,
    height=0.95
  ) +
  scale_fill_manual(
    values=DOT_BIOTYPE_COLORS,
    name="Gene type"
  ) +
  scale_y_discrete(
    limits=levels(
      dot_df$gene
    ),
    drop=FALSE
  ) +
  scale_x_continuous(
    expand=c(
      0,
      0
    )
  ) +
  labs(
    x=NULL,
    y=NULL
  ) +
  theme_void() +
  theme(
    legend.position="right",
    
    legend.title=element_text(
      face="bold",
      size=10
    ),
    
    legend.text=element_text(
      size=9
    )
  )

# ============================================================
# DOTPLOT PRINCIPAL
# ============================================================

p_dot <- ggplot(
  dot_df,
  aes(
    x=CellType,
    y=gene
  )
) +
  
  geom_point(
    aes(
      size=PercentPositive,
      color=AvgExpressionZ
    ),
    alpha=0.95
  ) +
  
  # --------------------------------------------------------
# LUMINAL B IZQUIERDA
# HEALTHY DERECHA
# --------------------------------------------------------

facet_grid(
  . ~ Condition,
  scales="free_x",
  space="free_x",
  labeller=as_labeller(
    c(
      "LuminalB"="LUMINAL B",
      "Healthy"="HEALTHY"
    )
  )
) +
  
  # --------------------------------------------------------
# COLOR DEL PUNTO = EXPRESION
# --------------------------------------------------------

scale_color_gradient2(
  low="#2166AC",
  mid="white",
  high="#B2182B",
  midpoint=0,
  limits=c(
    -2.5,
    2.5
  ),
  breaks=c(
    -2,
    -1,
    0,
    1,
    2
  ),
  name="Average expression\n(Z-score)"
) +
  
  # --------------------------------------------------------
# TAMANO DEL PUNTO = % SPOTS EXPRESANDO
# --------------------------------------------------------

scale_size_continuous(
  range=c(
    1,
    7
  ),
  limits=c(
    0,
    100
  ),
  breaks=c(
    25,
    50,
    75,
    100
  ),
  name="% spots\nexpressing"
) +
  
  scale_x_discrete(
    labels=CELLTYPE_LABELS_DOT
  ) +
  
  labs(
    x=NULL,
    y=NULL
  ) +
  
  theme_classic(
    base_size=12
  ) +
  
  theme(
    
    strip.background=element_blank(),
    
    strip.text=element_text(
      face="bold",
      size=14
    ),
    
    axis.text.x=element_text(
      angle=45,
      hjust=1,
      vjust=1,
      size=9
    ),
    
    # ------------------------------------------------------
    # NOMBRES DE TRANSCRITOS
    # ------------------------------------------------------
    
    axis.text.y=element_text(
      size=9,
      color="black"
    ),
    
    axis.ticks=element_blank(),
    
    legend.position="right",
    
    legend.title=element_text(
      face="bold",
      size=9
    ),
    
    legend.text=element_text(
      size=8
    ),
    
    panel.spacing.x=unit(
      1.5,
      "lines"
    ),
    
    plot.margin=margin(
      5,
      5,
      5,
      5
    )
  )

# ============================================================
# BARRA HORIZONTAL DE CONDICION
#
# LUMINAL B | HEALTHY
# ============================================================

condition_df <- data.frame(
  Condition=factor(
    c(
      "LuminalB",
      "Healthy"
    ),
    levels=c(
      "LuminalB",
      "Healthy"
    )
  ),
  y=1
)

p_condition <- ggplot(
  condition_df,
  aes(
    x=Condition,
    y=y,
    fill=Condition
  )
) +
  
  geom_tile(
    height=0.9
  ) +
  
  scale_fill_manual(
    values=DOT_CONDITION_COLORS,
    breaks=c(
      "LuminalB",
      "Healthy"
    ),
    labels=c(
      "Luminal B",
      "Healthy"
    ),
    name="Condition"
  ) +
  
  scale_x_discrete(
    expand=c(
      0,
      0
    )
  ) +
  
  scale_y_continuous(
    expand=c(
      0,
      0
    )
  ) +
  
  theme_void() +
  
  theme(
    legend.position="right",
    
    legend.title=element_text(
      face="bold",
      size=10
    ),
    
    legend.text=element_text(
      size=9
    )
  )

# ============================================================
# COMBINAR BIOTIPO + DOTPLOT
# ============================================================

p_main <- (
  p_biotype |
    p_dot
) +
  plot_layout(
    widths=c(
      0.40,
      15
    )
  )

# ============================================================
# COMBINAR BARRA DE CONDICION + DOTPLOT
#
# BARRA CONDITION ARRIBA
# DOTPLOT ABAJO
# ============================================================

p_dot_final <- (
  p_condition /
    p_main
) +
  plot_layout(
    heights=c(
      0.30,
      15
    )
  ) +
  plot_annotation(
    title="Healthy vs Luminal B | Top 25 mRNA + Top 25 lncRNA",
    
    theme=theme(
      plot.title=element_text(
        face="bold",
        size=16,
        hjust=0.5
      )
    )
  )

# ============================================================
# GUARDAR PNG
#
# MAS ALTO, NO MAS ANCHO
# ============================================================

ggsave(
  file.path(
    DOTPLOT_DIR,
    "DotPlot_Top25mRNA_Top25lncRNA.png"
  ),
  p_dot_final,
  width=16,
  height=20,
  dpi=300,
  bg="white"
)

# ============================================================
# GUARDAR PDF
# ============================================================

ggsave(
  file.path(
    DOTPLOT_DIR,
    "DotPlot_Top25mRNA_Top25lncRNA.pdf"
  ),
  p_dot_final,
  width=16,
  height=20
)

# ============================================================
# RESUMEN
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "DOTPLOT COMPLETADO\n"
)

cat(
  "============================================================\n"
)

cat(
  "Genes totales:",
  length(dot_genes),
  "\n"
)

cat(
  "mRNA:",
  sum(!is_lncRNA(dot_genes)),
  "\n"
)

cat(
  "lncRNA:",
  sum(is_lncRNA(dot_genes)),
  "\n"
)

cat(
  "\nCondiciones:\n"
)

cat(
  "Luminal B =",
  DOT_CONDITION_COLORS["LuminalB"],
  "\n"
)

cat(
  "Healthy =",
  DOT_CONDITION_COLORS["Healthy"],
  "\n"
)

cat(
  "\nBiotipos:\n"
)

cat(
  "mRNA =",
  DOT_BIOTYPE_COLORS["mRNA"],
  "\n"
)

cat(
  "lncRNA =",
  DOT_BIOTYPE_COLORS["lncRNA"],
  "\n"
)

cat(
  "\nGuardado en:\n",
  DOTPLOT_DIR,
  "\n"
)

cat(
  "============================================================\n"
)
# ============================================================
# 26. HEATMAP 2
# TOP 50 mRNA
# ============================================================

message(
  "========== HEATMAP mRNA =========="
)

make_heatmap(
  genes=top_mrna,
  filename_png=file.path(
    HEATMAP_MRNA_DIR,
    "Heatmap_Top50_mRNA.png"
  ),
  filename_pdf=file.path(
    HEATMAP_MRNA_DIR,
    "Heatmap_Top50_mRNA.pdf"
  ),
  title="Healthy vs Luminal B | Top 50 mRNA",
  mixed=FALSE
)

# ============================================================
# 27. HEATMAP 3
# TOP 50 lncRNA
# ============================================================

message(
  "========== HEATMAP lncRNA =========="
)

make_heatmap(
  genes=top_lnc,
  filename_png=file.path(
    HEATMAP_LNC_DIR,
    "Heatmap_Top50_lncRNA.png"
  ),
  filename_pdf=file.path(
    HEATMAP_LNC_DIR,
    "Heatmap_Top50_lncRNA.pdf"
  ),
  title="Healthy vs Luminal B | Top 50 lncRNA",
  mixed=FALSE
)

# ============================================================
# 28. PRINT FINAL
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "SCRIPT 05 COMPLETADO\n"
)

cat(
  "============================================================\n"
)

cat(
  "\nPARAMETROS:\n"
)

cat(
  "log2FC threshold:",
  LOG2FC_THRESHOLD,
  "\n"
)

cat(
  "FDR threshold:",
  FDR_THRESHOLD,
  "\n"
)

cat(
  "-log10(FDR) volcano:",
  -log10(FDR_THRESHOLD),
  "\n"
)

cat(
  "Min spots pseudobulk:",
  MIN_SPOTS_PSEUDOBULK,
  "\n"
)

cat(
  "Min pacientes por grupo:",
  MIN_PATIENTS_PER_GROUP,
  "\n"
)

cat(
  "\nCELL TYPES ANALIZADOS:\n"
)

print(
  valid_celltypes
)

cat(
  "\nRESUMEN DE:\n"
)

print(
  de_summary
)

cat(
  "\nVOLCANO TODOS LOS GENES:\n"
)

print(
  VOLCANO_ALL_DIR
)

cat(
  "\nVOLCANO lncRNA:\n"
)

print(
  VOLCANO_LNC_DIR
)

cat(
  "\nHEATMAP MIXED:\n"
)

print(
  file.path(
    HEATMAP_MIXED_DIR,
    "Heatmap_Top25mRNA_Top25lncRNA.png"
  )
)

cat(
  "\nHEATMAP mRNA:\n"
)

print(
  file.path(
    HEATMAP_MRNA_DIR,
    "Heatmap_Top50_mRNA.png"
  )
)

cat(
  "\nHEATMAP lncRNA:\n"
)

print(
  file.path(
    HEATMAP_LNC_DIR,
    "Heatmap_Top50_lncRNA.png"
  )
)

cat(
  "\nTABLAS:\n"
)

print(
  TABLE_DIR
)

cat(
  "\n============================================================\n"
)

gc()