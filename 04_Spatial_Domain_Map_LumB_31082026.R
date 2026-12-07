# ============================================================
# 04_Spatial_Domain_Maps.R
#
# VERSION CORREGIDA - BAJO CONSUMO DE MEMORIA
#
# ANALISIS:
# - Anotacion celular independiente POR SPOT
# - Homologada a los cell types reconocidos globalmente
# - Z-score global usando TODO el dataset
#
# MAPAS POR MUESTRA:
# 1. Spatially Resolved Cell Types
# 2. ER   = ESR1
# 3. PR   = PGR
# 4. HER2 = ERBB2
# 5. Ki67 = MKI67
# 6. Panel combinado
#
# IMPORTANTE:
# - NO acumula TIFFs en memoria
# - NO acumula ggplots en memoria
# - readTIFF(native=TRUE)
# - limpia memoria despues de cada muestra
# - puede continuar desde muestras ya terminadas
# ============================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(readxl)
library(rhdf5)
library(tiff)
library(patchwork)

set.seed(123)

# ============================================================
# PARAMETROS
# ============================================================

BASE_DIR <- "/Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs"

FINAL_DIR <- file.path(
  BASE_DIR,
  "SCRIPT_LuminalB_Final"
)

OBJECTS_DIR <- file.path(
  FINAL_DIR,
  "objects"
)

SPATIAL_DIR <- file.path(
  FINAL_DIR,
  "04_Spatial_Domain_Maps"
)

CELLTYPE_DIR <- file.path(
  SPATIAL_DIR,
  "01_CellType_Maps"
)

MARKER_DIR <- file.path(
  SPATIAL_DIR,
  "02_Surrogate_Marker_Maps"
)

PANEL_DIR <- file.path(
  SPATIAL_DIR,
  "03_Combined_Panels"
)

TABLE_DIR <- file.path(
  SPATIAL_DIR,
  "04_Tables"
)

SUMMARY_DIR <- file.path(
  SPATIAL_DIR,
  "05_Summary"
)

dir.create(
  CELLTYPE_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

dir.create(
  MARKER_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

dir.create(
  PANEL_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

dir.create(
  TABLE_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

dir.create(
  SUMMARY_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

# ============================================================
# CONTINUAR ANALISIS PREVIO
# ============================================================
#
# TRUE:
# si una muestra ya tiene panel PNG + panel PDF +
# Spatial_Annotation.csv, NO se vuelve a procesar.
# ============================================================

RESUME_EXISTING <- TRUE

# ============================================================
# PARAMETROS VISUALES
# ============================================================

CELLTYPE_SPOT_SIZE <- 6
CELLTYPE_SPOT_ALPHA <- 0.95
CELLTYPE_OVERLAY_ALPHA <- 0.05

EXPRESSION_SPOT_SIZE <- 3
EXPRESSION_SPOT_ALPHA <- 1
EXPRESSION_OVERLAY_ALPHA <- 0.10

# ============================================================
# BIOMARCADORES
# ============================================================

SURROGATE_MARKERS <- c(
  "ER"="ESR1",
  "PR"="PGR",
  "HER2"="ERBB2",
  "Ki67"="MKI67"
)

# ============================================================
# ARCHIVOS
# ============================================================

INPUT_OBJECT <- file.path(
  OBJECTS_DIR,
  "obj_de_complete.rds"
)

if(!file.exists(INPUT_OBJECT)){
  
  INPUT_OBJECT <- file.path(
    OBJECTS_DIR,
    "obj_annotated.rds"
  )
}

MARKER_FILE <- file.path(
  BASE_DIR,
  "Cell types breast cancer (1).xlsx"
)

if(!file.exists(INPUT_OBJECT)){
  stop(
    "No se encontro obj_de_complete.rds ni obj_annotated.rds."
  )
}

if(!file.exists(MARKER_FILE)){
  stop(
    "No se encontro: ",
    MARKER_FILE
  )
}

# ============================================================
# CARGAR OBJETO
# ============================================================

cat("\n============================================\n")
cat("04 SPATIAL DOMAIN MAPS - LOW MEMORY\n")
cat("============================================\n")

cat("\n========== CARGANDO OBJETO ==========\n")

obj <- readRDS(
  INPUT_OBJECT
)

if(!inherits(obj,"Seurat")){
  stop(
    "El archivo cargado no es un objeto Seurat."
  )
}

DefaultAssay(obj) <- "RNA"

required_metadata <- c(
  "sample_id",
  "patient_id",
  "replicate",
  "cell_type"
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(obj@meta.data)
)

if(length(missing_metadata)>0){
  
  stop(
    "Faltan columnas de metadata: ",
    paste(
      missing_metadata,
      collapse=", "
    )
  )
}

cat(
  "Genes:",
  nrow(obj),
  "\n"
)

cat(
  "Spots:",
  ncol(obj),
  "\n"
)

# ============================================================
# SEURAT V5
# ============================================================

if("JoinLayers" %in% getNamespaceExports("SeuratObject")){
  
  obj <- JoinLayers(
    obj,
    assay="RNA"
  )
}

# ============================================================
# MUESTRAS
# ============================================================

samples <- sort(
  unique(
    as.character(
      obj$sample_id
    )
  )
)

cat(
  "\nMuestras detectadas:",
  length(samples),
  "\n"
)

print(
  samples
)

# ============================================================
# CELL TYPES GLOBALES
# ============================================================

global_cell_types <- sort(
  unique(
    as.character(
      obj$cell_type
    )
  )
)

global_cell_types <- global_cell_types[
  !is.na(global_cell_types) &
    global_cell_types!="" &
    global_cell_types!="Unknown"
]

cat(
  "\n========== CELL TYPES GLOBALES ==========\n"
)

print(
  global_cell_types
)

cat(
  "\nNumero de cell types globales:",
  length(global_cell_types),
  "\n"
)

# ============================================================
# LEER EXCEL
# ============================================================

cat(
  "\n========== CARGANDO REFERENCIA CELULAR ==========\n"
)

reference_raw <- read_excel(
  MARKER_FILE,
  sheet=1
)

colnames(reference_raw) <- trimws(
  colnames(reference_raw)
)

required_cols <- c(
  "Cell type",
  "Marker genes"
)

if(!all(required_cols %in% colnames(reference_raw))){
  
  stop(
    "El Excel debe contener las columnas: ",
    paste(
      required_cols,
      collapse=", "
    )
  )
}

# ============================================================
# PARSEAR MARCADORES
# ============================================================

parse_marker_string <- function(x){
  
  if(
    length(x)==0 ||
    is.na(x)
  ){
    return(
      character(0)
    )
  }
  
  x <- trimws(
    as.character(x)
  )
  
  if(x==""){
    return(
      character(0)
    )
  }
  
  if(grepl("^c\\s*\\(",x)){
    
    x <- sub(
      "^c\\s*\\(",
      "",
      x
    )
    
    x <- sub(
      "\\)\\s*$",
      "",
      x
    )
  }
  
  x <- gsub(
    "\"|'",
    "",
    x
  )
  
  x <- gsub(
    "[\r\n]+",
    ",",
    x
  )
  
  x <- gsub(
    ";|\\||\t",
    ",",
    x
  )
  
  genes <- unlist(
    strsplit(
      x,
      ","
    )
  )
  
  genes <- trimws(
    genes
  )
  
  genes <- genes[
    genes!=""
  ]
  
  genes <- genes[
    !grepl(
      "^ENSG",
      genes
    )
  ]
  
  unique(
    genes
  )
}

# ============================================================
# CONSTRUIR REFERENCIA
# ============================================================

annotation_markers <- list()

for(i in seq_len(nrow(reference_raw))){
  
  ct <- trimws(
    as.character(
      reference_raw$`Cell type`[i]
    )
  )
  
  genes <- parse_marker_string(
    reference_raw$`Marker genes`[i]
  )
  
  if(
    is.na(ct) ||
    ct=="" ||
    length(genes)==0
  ){
    next
  }
  
  if(ct %in% names(annotation_markers)){
    
    annotation_markers[[ct]] <- unique(
      c(
        annotation_markers[[ct]],
        genes
      )
    )
    
  } else {
    
    annotation_markers[[ct]] <- genes
  }
}

# ============================================================
# HOMOLOGAR
# ============================================================

allowed_cell_types <- intersect(
  global_cell_types,
  names(annotation_markers)
)

annotation_markers <- annotation_markers[
  allowed_cell_types
]

cat(
  "\n========== CELL TYPES USADOS ==========\n"
)

print(
  names(annotation_markers)
)

# ============================================================
# MARCADORES PRESENTES
# ============================================================

annotation_markers_present <- lapply(
  annotation_markers,
  function(x){
    
    intersect(
      x,
      rownames(obj)
    )
  }
)

annotation_markers_present <- annotation_markers_present[
  lengths(annotation_markers_present)>0
]

if(length(annotation_markers_present)==0){
  
  stop(
    "No hay marcadores celulares presentes."
  )
}

marker_summary <- data.frame(
  cell_type=
    names(annotation_markers_present),
  
  markers_present=
    sapply(
      annotation_markers_present,
      length
    )
)

cat(
  "\n========== MARCADORES POR CELL TYPE ==========\n"
)

print(
  marker_summary,
  row.names=FALSE
)

write.csv(
  marker_summary,
  file.path(
    TABLE_DIR,
    "Spatial_CellType_Marker_Availability.csv"
  ),
  row.names=FALSE
)

# ============================================================
# GENES DE REFERENCIA
# ============================================================

reference_genes <- unique(
  unlist(
    annotation_markers_present
  )
)

reference_genes <- intersect(
  reference_genes,
  rownames(obj)
)

cat(
  "\nGenes de referencia:",
  length(reference_genes),
  "\n"
)

# ============================================================
# VERIFICAR BIOMARCADORES
# ============================================================

missing_surrogates <- setdiff(
  unname(SURROGATE_MARKERS),
  rownames(obj)
)

if(length(missing_surrogates)>0){
  
  stop(
    "Faltan biomarcadores: ",
    paste(
      missing_surrogates,
      collapse=", "
    )
  )
}

# ============================================================
# EXPRESION NORMALIZADA
# ============================================================

cat(
  "\n========== CARGANDO EXPRESION ==========\n"
)

expr_data <- GetAssayData(
  obj,
  assay="RNA",
  layer="data"
)

# ============================================================
# Z-SCORE GLOBAL
# ============================================================

cat(
  "\n========== CALIBRACION GLOBAL ==========\n"
)

expr_reference_global <- expr_data[
  reference_genes,
  ,
  drop=FALSE
]

# Solo esta matriz pequeña se vuelve densa:
# 329 genes x 6813 spots

expr_reference_global <- as.matrix(
  expr_reference_global
)

expr_z_global <- t(
  scale(
    t(
      expr_reference_global
    )
  )
)

expr_z_global[
  !is.finite(expr_z_global)
] <- 0

# Ya no necesitamos esta copia
rm(
  expr_reference_global
)

invisible(
  gc(full=TRUE)
)

cat(
  "Genes usados:",
  nrow(expr_z_global),
  "\n"
)

cat(
  "Spots usados:",
  ncol(expr_z_global),
  "\n"
)

# ============================================================
# PALETA GLOBAL
# ============================================================

cell_colors <- setNames(
  grDevices::hcl.colors(
    length(global_cell_types),
    palette="Dark 3"
  ),
  global_cell_types
)

# ============================================================
# LEER H5
# ============================================================

read_spatial_h5 <- function(sample_id){
  
  h5_file <- file.path(
    BASE_DIR,
    paste0(
      sample_id,
      ".h5"
    )
  )
  
  if(!file.exists(h5_file)){
    
    stop(
      "No se encontro: ",
      h5_file
    )
  }
  
  barcodes <- h5read(
    h5_file,
    "/barcode"
  )
  
  coords <- h5read(
    h5_file,
    "/coords"
  )
  
  barcodes <- as.character(
    barcodes
  )
  
  coords <- as.matrix(
    coords
  )
  
  if(
    nrow(coords)==2 &&
    ncol(coords)!=2
  ){
    
    coords <- t(
      coords
    )
  }
  
  if(ncol(coords)!=2){
    
    stop(
      "Formato inesperado de /coords para ",
      sample_id
    )
  }
  
  df <- data.frame(
    barcode=barcodes,
    x=coords[,1],
    y=coords[,2],
    stringsAsFactors=FALSE
  )
  
  df$spot_id <- paste0(
    sample_id,
    "_",
    df$barcode
  )
  
  df
}

# ============================================================
# LEER H&E - BAJO CONSUMO
# ============================================================

read_he_image <- function(sample_id){
  
  tif_file <- file.path(
    BASE_DIR,
    paste0(
      sample_id,
      ".tif"
    )
  )
  
  if(!file.exists(tif_file)){
    
    stop(
      "No se encontro: ",
      tif_file
    )
  }
  
  # MUY IMPORTANTE:
  # native=TRUE evita convertir la imagen completa
  # en un enorme array numerico.
  
  readTIFF(
    tif_file,
    native=TRUE
  )
}

# ============================================================
# PREPARAR MUESTRA
# ============================================================

prepare_sample <- function(sample_id){
  
  spatial_df <- read_spatial_h5(
    sample_id
  )
  
  meta <- obj@meta.data
  
  meta$spot_id <- rownames(
    meta
  )
  
  meta_sample <- meta[
    meta$sample_id==sample_id,
    ,
    drop=FALSE
  ]
  
  df <- merge(
    spatial_df,
    meta_sample,
    by="spot_id",
    all=FALSE
  )
  
  if(nrow(df)==0){
    
    stop(
      "No hubo spots coincidentes para ",
      sample_id
    )
  }
  
  cat(
    "\n",
    sample_id,
    " | H5:",
    nrow(spatial_df),
    "| Seurat:",
    nrow(meta_sample),
    "| matched:",
    nrow(df),
    "| ",
    round(
      100*nrow(df)/nrow(spatial_df),
      2
    ),
    "%\n",
    sep=""
  )
  
  df
}

# ============================================================
# ANOTACION POR SPOT
# ============================================================

annotate_spatial_spots <- function(df){
  
  sample_spots <- intersect(
    df$spot_id,
    colnames(expr_z_global)
  )
  
  expr_z_sample <- expr_z_global[
    ,
    sample_spots,
    drop=FALSE
  ]
  
  spot_score_matrix <- matrix(
    NA_real_,
    nrow=length(annotation_markers_present),
    ncol=ncol(expr_z_sample)
  )
  
  rownames(
    spot_score_matrix
  ) <- names(
    annotation_markers_present
  )
  
  colnames(
    spot_score_matrix
  ) <- colnames(
    expr_z_sample
  )
  
  for(ct in names(annotation_markers_present)){
    
    genes_ct <- intersect(
      annotation_markers_present[[ct]],
      rownames(expr_z_sample)
    )
    
    if(length(genes_ct)==0){
      next
    }
    
    spot_score_matrix[
      ct,
    ] <- colMeans(
      expr_z_sample[
        genes_ct,
        ,
        drop=FALSE
      ],
      na.rm=TRUE
    )
  }
  
  dominant_cell_type <- apply(
    spot_score_matrix,
    2,
    function(x){
      
      if(all(is.na(x))){
        return("Unknown")
      }
      
      names(x)[
        which.max(x)
      ]
    }
  )
  
  dominant_score <- apply(
    spot_score_matrix,
    2,
    function(x){
      
      if(all(is.na(x))){
        return(NA_real_)
      }
      
      max(
        x,
        na.rm=TRUE
      )
    }
  )
  
  second_score <- apply(
    spot_score_matrix,
    2,
    function(x){
      
      values <- sort(
        x,
        decreasing=TRUE,
        na.last=NA
      )
      
      if(length(values)<2){
        return(NA_real_)
      }
      
      values[2]
    }
  )
  
  score_margin <- dominant_score-second_score
  
  df$dominant_cell_type <- unname(
    dominant_cell_type[
      df$spot_id
    ]
  )
  
  df$dominant_score <- unname(
    dominant_score[
      df$spot_id
    ]
  )
  
  df$score_margin <- unname(
    score_margin[
      df$spot_id
    ]
  )
  
  list(
    df=df,
    score_matrix=spot_score_matrix
  )
}

# ============================================================
# CELL TYPE MAP
# ============================================================

make_celltype_map <- function(
    df,
    he_img,
    sample_id
){
  
  img_h <- dim(
    he_img
  )[1]
  
  img_w <- dim(
    he_img
  )[2]
  
  ggplot() +
    
    annotation_raster(
      he_img,
      xmin=0,
      xmax=img_w,
      ymin=0,
      ymax=img_h,
      interpolate=FALSE
    ) +
    
    annotate(
      "rect",
      xmin=0,
      xmax=img_w,
      ymin=0,
      ymax=img_h,
      fill="white",
      alpha=CELLTYPE_OVERLAY_ALPHA
    ) +
    
    geom_point(
      data=df,
      aes(
        x=x,
        y=y,
        color=dominant_cell_type
      ),
      size=CELLTYPE_SPOT_SIZE,
      alpha=CELLTYPE_SPOT_ALPHA,
      stroke=0,
      shape=16
    ) +
    
    scale_color_manual(
      values=cell_colors,
      breaks=global_cell_types,
      drop=FALSE
    ) +
    
    scale_x_continuous(
      limits=c(
        0,
        img_w
      ),
      expand=c(0,0)
    ) +
    
    scale_y_reverse(
      limits=c(
        img_h,
        0
      ),
      expand=c(0,0)
    ) +
    
    coord_fixed(
      ratio=1,
      clip="on"
    ) +
    
    labs(
      title="Spatially Resolved Cell Types",
      color="Cell type"
    ) +
    
    theme_void() +
    
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=18
      ),
      
      legend.title=element_text(
        face="bold",
        size=11
      ),
      
      legend.text=element_text(
        size=9
      )
    )
}

# ============================================================
# MAPA DE EXPRESION
# ============================================================

make_expression_map <- function(
    gene,
    display_name,
    df,
    he_img
){
  
  img_h <- dim(
    he_img
  )[1]
  
  img_w <- dim(
    he_img
  )[2]
  
  plot_df <- df
  
  plot_df$expression <- as.numeric(
    expr_data[
      gene,
      plot_df$spot_id
    ]
  )
  
  ggplot() +
    
    annotation_raster(
      he_img,
      xmin=0,
      xmax=img_w,
      ymin=0,
      ymax=img_h,
      interpolate=FALSE
    ) +
    
    annotate(
      "rect",
      xmin=0,
      xmax=img_w,
      ymin=0,
      ymax=img_h,
      fill="white",
      alpha=EXPRESSION_OVERLAY_ALPHA
    ) +
    
    geom_point(
      data=plot_df,
      aes(
        x=x,
        y=y,
        color=expression
      ),
      size=EXPRESSION_SPOT_SIZE,
      alpha=EXPRESSION_SPOT_ALPHA,
      stroke=0,
      shape=16
    ) +
    
    scale_color_gradient(
      low="#08306B",
      high="#40E0D0" 
    ) +
    
    scale_x_continuous(
      limits=c(
        0,
        img_w
      ),
      expand=c(0,0)
    ) +
    
    scale_y_reverse(
      limits=c(
        img_h,
        0
      ),
      expand=c(0,0)
    ) +
    
    coord_fixed(
      ratio=1,
      clip="on"
    ) +
    
    labs(
      title=display_name,
      color=gene,
      x="x",
      y="y"
    ) +
    
    theme_classic() +
    
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold",
        size=18
      ),
      
      axis.title=element_text(
        face="bold",
        size=12
      ),
      
      axis.text=element_text(
        size=8
      ),
      
      legend.title=element_text(
        face="bold",
        size=10
      ),
      
      legend.text=element_text(
        size=9
      )
    )
}

# ============================================================
# CONTENEDOR PEQUENO
# ============================================================
#
# Solo guardamos distribuciones.
# NO guardamos plots.
# NO guardamos tablas spot-by-spot en RAM.
# ============================================================

all_distribution_tables <- list()

# ============================================================
# LOOP PRINCIPAL
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "GENERANDO MAPAS SPA63-SPA77\n"
)

cat(
  "============================================\n"
)

for(sample_id in samples){
  
  # ========================================================
  # VERIFICAR SI YA ESTA COMPLETA
  # ========================================================
  
  panel_png <- file.path(
    PANEL_DIR,
    paste0(
      sample_id,
      "_SurrogateMarkers_CellTypes_PANEL.png"
    )
  )
  
  panel_pdf <- file.path(
    PANEL_DIR,
    paste0(
      sample_id,
      "_SurrogateMarkers_CellTypes_PANEL.pdf"
    )
  )
  
  annotation_csv <- file.path(
    TABLE_DIR,
    paste0(
      sample_id,
      "_Spatial_Annotation.csv"
    )
  )
  
  distribution_csv <- file.path(
    TABLE_DIR,
    paste0(
      sample_id,
      "_CellType_Distribution.csv"
    )
  )
  
  # ========================================================
  # SI YA EXISTE, OMITIR
  # ========================================================
  
  if(
    RESUME_EXISTING &&
    file.exists(panel_png) &&
    file.exists(panel_pdf) &&
    file.exists(annotation_csv) &&
    file.exists(distribution_csv)
  ){
    
    cat(
      "\n",
      sample_id,
      " ya completada -> OMITIENDO\n",
      sep=""
    )
    
    # Cargar solamente la distribucion pequeña
    old_distribution <- read.csv(
      distribution_csv,
      stringsAsFactors=FALSE
    )
    
    all_distribution_tables[[
      sample_id
    ]] <- old_distribution
    
    rm(
      old_distribution
    )
    
    next
  }
  
  cat(
    "\n============================================\n"
  )
  
  cat(
    "MUESTRA:",
    sample_id,
    "\n"
  )
  
  cat(
    "============================================\n"
  )
  
  # ========================================================
  # DATOS
  # ========================================================
  
  df <- prepare_sample(
    sample_id
  )
  
  he_img <- read_he_image(
    sample_id
  )
  
  cat(
    "H&E cargada:",
    dim(he_img)[2],
    "x",
    dim(he_img)[1],
    "px\n"
  )
  
  annotation_result <- annotate_spatial_spots(
    df
  )
  
  df <- annotation_result$df
  
  spot_score_matrix <- annotation_result$score_matrix
  
  # Ya no necesitamos el contenedor
  rm(
    annotation_result
  )
  
  # ========================================================
  # CONTROL
  # ========================================================
  
  cat(
    "\nDominant cell types:\n"
  )
  
  print(
    sort(
      table(
        df$dominant_cell_type
      ),
      decreasing=TRUE
    )
  )
  
  # ========================================================
  # CELL TYPE MAP
  # ========================================================
  
  p_celltype <- make_celltype_map(
    df=df,
    he_img=he_img,
    sample_id=sample_id
  )
  
  ggsave(
    filename=file.path(
      CELLTYPE_DIR,
      paste0(
        sample_id,
        "_Spatial_CellTypes.png"
      )
    ),
    plot=p_celltype,
    width=11,
    height=9,
    dpi=300,
    bg="white"
  )
  
  # ========================================================
  # EXPRESSION MAPS
  # ========================================================
  
  p_esr1 <- make_expression_map(
    gene="ESR1",
    display_name="ER",
    df=df,
    he_img=he_img
  )
  
  p_pgr <- make_expression_map(
    gene="PGR",
    display_name="PR",
    df=df,
    he_img=he_img
  )
  
  p_erbb2 <- make_expression_map(
    gene="ERBB2",
    display_name="HER2",
    df=df,
    he_img=he_img
  )
  
  p_mki67 <- make_expression_map(
    gene="MKI67",
    display_name="Ki67",
    df=df,
    he_img=he_img
  )
  
  # ========================================================
  # GUARDAR EXPRESSION MAPS
  # ========================================================
  
  ggsave(
    filename=file.path(
      MARKER_DIR,
      paste0(
        sample_id,
        "_ER_ESR1.png"
      )
    ),
    plot=p_esr1,
    width=7,
    height=6,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    filename=file.path(
      MARKER_DIR,
      paste0(
        sample_id,
        "_PR_PGR.png"
      )
    ),
    plot=p_pgr,
    width=7,
    height=6,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    filename=file.path(
      MARKER_DIR,
      paste0(
        sample_id,
        "_HER2_ERBB2.png"
      )
    ),
    plot=p_erbb2,
    width=7,
    height=6,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    filename=file.path(
      MARKER_DIR,
      paste0(
        sample_id,
        "_Ki67_MKI67.png"
      )
    ),
    plot=p_mki67,
    width=7,
    height=6,
    dpi=300,
    bg="white"
  )
  
  # ========================================================
  # PANEL
  # ========================================================
  
  panel_design <- "
ABC
DEC
"
  
  p_panel <- (
    p_esr1 +
      p_pgr +
      p_celltype +
      p_erbb2 +
      p_mki67
  ) +
    plot_layout(
      design=panel_design,
      widths=c(
        1,
        1,
        1.65
      )
    ) +
    plot_annotation(
      title=sample_id,
      theme=theme(
        plot.title=element_text(
          hjust=0.5,
          face="bold",
          size=20
        )
      )
    )
  
  ggsave(
    filename=panel_png,
    plot=p_panel,
    width=22,
    height=11,
    dpi=300,
    bg="white"
  )
  
  ggsave(
    filename=panel_pdf,
    plot=p_panel,
    width=22,
    height=11
  )
  
  # ========================================================
  # EXPRESION PARA TABLA
  # ========================================================
  
  df$ESR1 <- as.numeric(
    expr_data[
      "ESR1",
      df$spot_id
    ]
  )
  
  df$PGR <- as.numeric(
    expr_data[
      "PGR",
      df$spot_id
    ]
  )
  
  df$ERBB2 <- as.numeric(
    expr_data[
      "ERBB2",
      df$spot_id
    ]
  )
  
  df$MKI67 <- as.numeric(
    expr_data[
      "MKI67",
      df$spot_id
    ]
  )
  
  # ========================================================
  # EXPORTAR ANOTACION
  # ========================================================
  
  spatial_export <- df[
    ,
    c(
      "spot_id",
      "barcode",
      "x",
      "y",
      "sample_id",
      "patient_id",
      "replicate",
      "dominant_cell_type",
      "dominant_score",
      "score_margin",
      "ESR1",
      "PGR",
      "ERBB2",
      "MKI67"
    ),
    drop=FALSE
  ]
  
  write.csv(
    spatial_export,
    annotation_csv,
    row.names=FALSE
  )
  
  # ========================================================
  # SCORE MATRIX
  # ========================================================
  
  score_export <- data.frame(
    cell_type=
      rownames(
        spot_score_matrix
      ),
    spot_score_matrix,
    check.names=FALSE
  )
  
  write.csv(
    score_export,
    file.path(
      TABLE_DIR,
      paste0(
        sample_id,
        "_CellType_Scores_BySpot.csv"
      )
    ),
    row.names=FALSE
  )
  
  # ========================================================
  # DISTRIBUCION
  # ========================================================
  
  distribution <- as.data.frame(
    table(
      df$dominant_cell_type
    )
  )
  
  colnames(
    distribution
  ) <- c(
    "cell_type",
    "spots"
  )
  
  distribution$percent <- (
    distribution$spots /
      sum(
        distribution$spots
      )
  ) * 100
  
  distribution$sample_id <- sample_id
  
  distribution$patient_id <- unique(
    as.character(
      df$patient_id
    )
  )[1]
  
  distribution$replicate <- unique(
    as.character(
      df$replicate
    )
  )[1]
  
  write.csv(
    distribution,
    distribution_csv,
    row.names=FALSE
  )
  
  all_distribution_tables[[
    sample_id
  ]] <- distribution
  
  # ========================================================
  # LIMPIEZA COMPLETA DE LA MUESTRA
  # ========================================================
  
  cat(
    "\nLiberando memoria de ",
    sample_id,
    "...\n",
    sep=""
  )
  
  rm(
    p_celltype,
    p_esr1,
    p_pgr,
    p_erbb2,
    p_mki67,
    p_panel,
    he_img,
    spot_score_matrix,
    score_export,
    spatial_export,
    distribution,
    df
  )
  
  invisible(
    gc(full=TRUE)
  )
  
  cat(
    sample_id,
    " completada.\n"
  )
}

# ============================================================
# RESUMEN FINAL
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "GENERANDO RESUMEN FINAL\n"
)

cat(
  "============================================\n"
)

# ============================================================
# ASEGURAR DISTRIBUCIONES DE TODAS LAS MUESTRAS
# ============================================================

for(sample_id in samples){
  
  if(
    !sample_id %in% names(
      all_distribution_tables
    )
  ){
    
    distribution_csv <- file.path(
      TABLE_DIR,
      paste0(
        sample_id,
        "_CellType_Distribution.csv"
      )
    )
    
    if(file.exists(distribution_csv)){
      
      all_distribution_tables[[
        sample_id
      ]] <- read.csv(
        distribution_csv,
        stringsAsFactors=FALSE
      )
    }
  }
}

# ============================================================
# COMBINAR DISTRIBUCIONES
# ============================================================

if(length(all_distribution_tables)>0){
  
  distribution_all <- bind_rows(
    all_distribution_tables
  )
  
  write.csv(
    distribution_all,
    file.path(
      SUMMARY_DIR,
      "All_Samples_CellType_Distribution.csv"
    ),
    row.names=FALSE
  )
  
  # ========================================================
  # TABLA WIDE DE SPOTS
  # ========================================================
  
  distribution_wide <- xtabs(
    spots ~ sample_id + cell_type,
    data=distribution_all
  )
  
  write.csv(
    as.data.frame.matrix(
      distribution_wide
    ),
    file.path(
      SUMMARY_DIR,
      "CellType_Counts_By_Sample.csv"
    )
  )
  
  # ========================================================
  # TABLA WIDE DE PORCENTAJES
  # ========================================================
  
  percent_wide <- xtabs(
    percent ~ sample_id + cell_type,
    data=distribution_all
  )
  
  write.csv(
    as.data.frame.matrix(
      percent_wide
    ),
    file.path(
      SUMMARY_DIR,
      "CellType_Percent_By_Sample.csv"
    )
  )
}

# ============================================================
# GUARDAR OBJETO PEQUENO CON ANOTACION ESPACIAL
# ============================================================
#
# Reconstruimos dominant_cell_type desde los CSV ya guardados.
# No necesitamos conservar las imagenes.
# ============================================================

cat(
  "\n========== INCORPORANDO ANOTACION ESPACIAL ==========\n"
)

obj$spatial_cell_type <- NA_character_
obj$spatial_celltype_score <- NA_real_
obj$spatial_celltype_margin <- NA_real_

for(sample_id in samples){
  
  annotation_csv <- file.path(
    TABLE_DIR,
    paste0(
      sample_id,
      "_Spatial_Annotation.csv"
    )
  )
  
  if(!file.exists(annotation_csv)){
    next
  }
  
  tmp <- read.csv(
    annotation_csv,
    stringsAsFactors=FALSE
  )
  
  matched <- intersect(
    tmp$spot_id,
    colnames(obj)
  )
  
  if(length(matched)==0){
    next
  }
  
  idx_tmp <- match(
    matched,
    tmp$spot_id
  )
  
  idx_obj <- match(
    matched,
    colnames(obj)
  )
  
  obj$spatial_cell_type[
    idx_obj
  ] <- tmp$dominant_cell_type[
    idx_tmp
  ]
  
  obj$spatial_celltype_score[
    idx_obj
  ] <- tmp$dominant_score[
    idx_tmp
  ]
  
  obj$spatial_celltype_margin[
    idx_obj
  ] <- tmp$score_margin[
    idx_tmp
  ]
  
  rm(
    tmp,
    matched,
    idx_tmp,
    idx_obj
  )
}

# ============================================================
# GUARDAR OBJETO FINAL
# ============================================================

OUTPUT_OBJECT <- file.path(
  OBJECTS_DIR,
  "obj_spatial_complete.rds"
)

saveRDS(
  obj,
  OUTPUT_OBJECT
)

# ============================================================
# FINAL
# ============================================================

cat(
  "\n============================================\n"
)

cat(
  "SCRIPT 04 COMPLETADO\n"
)

cat(
  "============================================\n"
)

cat(
  "\nObjeto guardado:\n",
  OUTPUT_OBJECT,
  "\n"
)

cat(
  "\nResultados espaciales:\n",
  SPATIAL_DIR,
  "\n"
)

cat(
  "\nMuestras procesadas:",
  length(samples),
  "\n"
)

cat(
  "\nCell types espaciales:\n"
)

print(
  sort(
    table(
      obj$spatial_cell_type,
      useNA="ifany"
    ),
    decreasing=TRUE
  )
)

invisible(
  gc(full=TRUE)
)

cat(
  "\n========== FIN ==========\n"
)