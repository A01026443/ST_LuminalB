# ============================================================
# 03_Differential_Expression.R
#
# EXPRESION DIFERENCIAL ENTRE TIPOS CELULARES
#
# OUTPUTS:
# - DE pairwise entre todos los tipos celulares
# - Genes UP / DOWN
# - lncRNAs UP / DOWN
# - Volcano pairwise + Pie UP/DOWN
# - Volcano lncRNA pairwise + Pie UP/DOWN
# - Volcano GLOBAL: cada cell type vs resto
#
# EXACTAMENTE 3 HEATMAPS:
#
# 1. Top 25 mRNAs + Top 25 lncRNAs globales
# 2. Top 50 mRNAs globales
# 3. Top 50 lncRNAs globales
#
# Heatmaps:
# ROJO = mayor expresion relativa
# AZUL = menor expresion relativa
# Z-score = -2.5 a +2.5
#
# Heatmap mixto:
# VERDE = mRNA
# NARANJA = lncRNA
# ============================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(tibble)
library(ggrepel)
library(pheatmap)
library(patchwork)

set.seed(123)

# ============================================================
# PARAMETROS
# ============================================================

FC_LINEAR <- 1.5
LOG2FC_THRESHOLD <- log2(FC_LINEAR)
PADJ_THRESHOLD <- 0.05

MIN_PCT <- 0.10
TEST_USE <- "wilcox"

TOP_LABELS <- 10

# Heatmap mixto
TOP_MIXED_MRNA <- 25
TOP_MIXED_LNCRNA <- 25

# Heatmaps individuales
TOP_ONLY_MRNA <- 50
TOP_ONLY_LNCRNA <- 50

ZSCORE_LIMIT <- 2.5

# Preview durante corrida
SHOW_VOLCANO_PLOTS <- TRUE
N_VOLCANO_PREVIEW <- 4

# Colores DE
COLOR_UP <- "#B2182B"
COLOR_DOWN <- "#2166AC"
COLOR_NS <- "grey80"

# Colores transcript type
COLOR_MRNA <- "#2E8B57"
COLOR_LNCRNA <- "#E67E22"

# ============================================================
# DIRECTORIOS
# ============================================================

BASE_DIR <- "/Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs"
FINAL_DIR <- file.path(BASE_DIR,"SCRIPT_LuminalB_Final")

DE_DIR <- file.path(FINAL_DIR,"03_Differential_Expression")
OBJECTS_DIR <- file.path(FINAL_DIR,"objects")
TABLE_DIR <- file.path(DE_DIR,"tables")
VOLCANO_DIR <- file.path(DE_DIR,"volcano")
VOLCANO_LNC_DIR <- file.path(DE_DIR,"volcano_lncRNA")
HEATMAP_DIR <- file.path(DE_DIR,"heatmaps")
GLOBAL_DIR <- file.path(DE_DIR,"global")

dir.create(DE_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(VOLCANO_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(VOLCANO_LNC_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(HEATMAP_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(GLOBAL_DIR,recursive=TRUE,showWarnings=FALSE)

# ============================================================
# CARGAR OBJETO
# ============================================================

INPUT_OBJECT <- file.path(OBJECTS_DIR,"obj_annotated.rds")

if(!file.exists(INPUT_OBJECT)){
  stop("No se encontro:\n",INPUT_OBJECT,"\nEjecuta primero 02_CellType_Annotation.R")
}

cat("\n========== CARGANDO OBJETO ==========\n")

obj <- readRDS(INPUT_OBJECT)

if(!inherits(obj,"Seurat")){
  stop("El archivo no es un objeto Seurat.")
}

DefaultAssay(obj) <- "RNA"

if(!"cell_type" %in% colnames(obj@meta.data)){
  stop("No existe obj$cell_type.")
}

cat("Genes:",nrow(obj),"\n")
cat("Spots:",ncol(obj),"\n")

cat("\n========== TIPOS CELULARES ==========\n")
print(table(obj$cell_type))

# ============================================================
# SEURAT V5
# ============================================================

if("JoinLayers" %in% getNamespaceExports("SeuratObject")){
  obj <- JoinLayers(obj,assay="RNA")
}

# ============================================================
# IDENTIFICAR lncRNAs
# ============================================================
#
# Patrones conservadores.
#
# Evita falsos positivos como:
# AP1M2
# AP1S1
# AP2M1
# AP3D1
# etc.
# ============================================================

make_lnc_master <- function(obj){
  
  genes <- rownames(obj)
  
  known_lncRNAs <- c(
    "MALAT1","NEAT1","XIST","HOTAIR","H19",
    "TUG1","GAS5","PVT1","DANCR","ZFAS1",
    "MEG3","NORAD"
  )
  
  is_lnc <- (
    grepl("^LINC[0-9]+",genes) |
      grepl("^AC[0-9]{3,}",genes) |
      grepl("^AL[0-9]{3,}",genes) |
      grepl("^AP[0-9]{3,}",genes) |
      grepl("^SNHG[0-9]+",genes) |
      grepl("-AS[0-9]*$",genes) |
      genes %in% known_lncRNAs
  )
  
  unique(genes[is_lnc])
}

lnc_master <- make_lnc_master(obj)
lnc_master <- intersect(lnc_master,rownames(obj))

cat("\nlncRNAs detectados:",length(lnc_master),"\n")

# ============================================================
# CONTROL DE FALSOS POSITIVOS AP
# ============================================================

suspicious_ap <- lnc_master[
  grepl("^AP[0-9][A-Z]",lnc_master)
]

if(length(suspicious_ap)>0){
  cat("\nADVERTENCIA: revisar posibles falsos positivos AP:\n")
  print(suspicious_ap)
}

write.csv(
  data.frame(gene=lnc_master),
  file.path(DE_DIR,"lncRNA_master_used.csv"),
  row.names=FALSE
)

# ============================================================
# FUNCIONES AUXILIARES
# ============================================================

safe_name <- function(x){
  gsub("[^A-Za-z0-9._-]+","_",x)
}

classify_gene <- function(x){
  ifelse(x %in% lnc_master,"lncRNA","mRNA")
}

# ============================================================
# PIE CHART UP / DOWN
# ============================================================

make_pie <- function(n_up,n_down,title="DEGs"){
  
  pie_df <- data.frame(
    regulation=c("UP","DOWN"),
    count=c(n_up,n_down)
  )
  
  pie_df$regulation <- factor(
    pie_df$regulation,
    levels=c("UP","DOWN")
  )
  
  if(sum(pie_df$count)==0){
    
    return(
      ggplot() +
        annotate(
          "text",
          x=0,y=0,
          label="No significant\nDE genes",
          size=5
        ) +
        xlim(-1,1) +
        ylim(-1,1) +
        theme_void() +
        ggtitle(title) +
        theme(
          plot.title=element_text(
            hjust=0.5,
            face="bold"
          )
        )
    )
  }
  
  pie_df <- pie_df[
    pie_df$count>0,
    ,
    drop=FALSE
  ]
  
  ggplot(
    pie_df,
    aes(
      x="",
      y=count,
      fill=regulation
    )
  ) +
    geom_col(
      width=1,
      color="white"
    ) +
    coord_polar(theta="y") +
    geom_text(
      aes(label=count),
      position=position_stack(vjust=0.5),
      color="white",
      fontface="bold",
      size=5
    ) +
    scale_fill_manual(
      values=c(
        "UP"=COLOR_UP,
        "DOWN"=COLOR_DOWN
      ),
      drop=FALSE
    ) +
    labs(
      title=title,
      fill=NULL
    ) +
    theme_void() +
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold"
      ),
      legend.position="bottom"
    )
}

# ============================================================
# TIPOS CELULARES
# ============================================================

cell_types <- sort(
  unique(
    as.character(obj$cell_type)
  )
)

cell_types <- cell_types[
  !is.na(cell_types) &
    cell_types!="" &
    cell_types!="Unknown"
]

if(length(cell_types)<2){
  stop("Se necesitan al menos 2 tipos celulares.")
}

cat("\nTipos celulares:",length(cell_types),"\n")

Idents(obj) <- "cell_type"

# ============================================================
# COMPARACIONES PAIRWISE
# ============================================================

comparisons <- combn(
  cell_types,
  2,
  simplify=FALSE
)

cat("Comparaciones pairwise:",length(comparisons),"\n")

all_de_results <- list()
summary_results <- list()

# ============================================================
# LOOP PAIRWISE
# ============================================================

for(k in seq_along(comparisons)){
  
  ct1 <- comparisons[[k]][1]
  ct2 <- comparisons[[k]][2]
  
  cat("\n============================================\n")
  cat("DE:",ct1,"vs",ct2,"\n")
  cat("============================================\n")
  
  n1 <- sum(obj$cell_type==ct1,na.rm=TRUE)
  n2 <- sum(obj$cell_type==ct2,na.rm=TRUE)
  
  cat("Spots ",ct1,": ",n1,"\n",sep="")
  cat("Spots ",ct2,": ",n2,"\n",sep="")
  
  if(n1<10 || n2<10){
    cat("Comparacion omitida por pocos spots.\n")
    next
  }
  
  # ==========================================================
  # FINDMARKERS
  # ==========================================================
  
  de <- FindMarkers(
    obj,
    ident.1=ct1,
    ident.2=ct2,
    assay="RNA",
    test.use=TEST_USE,
    min.pct=MIN_PCT,
    logfc.threshold=0,
    only.pos=FALSE
  )
  
  if(nrow(de)==0){
    next
  }
  
  de <- de %>%
    rownames_to_column("gene")
  
  fc_col <- intersect(
    c("avg_log2FC","avg_logFC"),
    colnames(de)
  )[1]
  
  if(is.na(fc_col)){
    stop("No se encontro columna log2FC.")
  }
  
  if(fc_col!="avg_log2FC"){
    colnames(de)[colnames(de)==fc_col] <- "avg_log2FC"
  }
  
  # ==========================================================
  # CLASIFICACION
  # ==========================================================
  
  de <- de %>%
    mutate(
      group_1=ct1,
      group_2=ct2,
      
      gene_type=classify_gene(gene),
      
      regulation=case_when(
        
        p_val_adj < PADJ_THRESHOLD &
          avg_log2FC >= LOG2FC_THRESHOLD
        ~ "UP",
        
        p_val_adj < PADJ_THRESHOLD &
          avg_log2FC <= -LOG2FC_THRESHOLD
        ~ "DOWN",
        
        TRUE ~ "NS"
      ),
      
      direction=case_when(
        
        regulation=="UP"
        ~ paste0("UP_in_",ct1),
        
        regulation=="DOWN"
        ~ paste0("UP_in_",ct2),
        
        TRUE ~ "NS"
      ),
      
      neg_log10_padj=
        -log10(p_val_adj + 1e-300)
    )
  
  comp_name <- paste0(
    safe_name(ct1),
    "_vs_",
    safe_name(ct2)
  )
  
  # ==========================================================
  # TABLAS
  # ==========================================================
  
  de_sig <- de %>%
    filter(regulation!="NS")
  
  de_up <- de %>%
    filter(regulation=="UP") %>%
    arrange(desc(avg_log2FC))
  
  de_down <- de %>%
    filter(regulation=="DOWN") %>%
    arrange(avg_log2FC)
  
  de_lnc <- de %>%
    filter(gene_type=="lncRNA")
  
  lnc_up <- de_lnc %>%
    filter(regulation=="UP") %>%
    arrange(desc(avg_log2FC))
  
  lnc_down <- de_lnc %>%
    filter(regulation=="DOWN") %>%
    arrange(avg_log2FC)
  
  write.csv(
    de,
    file.path(TABLE_DIR,paste0(comp_name,"_ALL.csv")),
    row.names=FALSE
  )
  
  write.csv(
    de_sig,
    file.path(TABLE_DIR,paste0(comp_name,"_SIGNIFICANT.csv")),
    row.names=FALSE
  )
  
  write.csv(
    de_up,
    file.path(TABLE_DIR,paste0(comp_name,"_UP.csv")),
    row.names=FALSE
  )
  
  write.csv(
    de_down,
    file.path(TABLE_DIR,paste0(comp_name,"_DOWN.csv")),
    row.names=FALSE
  )
  
  write.csv(
    de_lnc,
    file.path(TABLE_DIR,paste0(comp_name,"_lncRNA_ALL.csv")),
    row.names=FALSE
  )
  
  write.csv(
    lnc_up,
    file.path(TABLE_DIR,paste0(comp_name,"_lncRNA_UP.csv")),
    row.names=FALSE
  )
  
  write.csv(
    lnc_down,
    file.path(TABLE_DIR,paste0(comp_name,"_lncRNA_DOWN.csv")),
    row.names=FALSE
  )
  
  # ==========================================================
  # RESUMEN
  # ==========================================================
  
  summary_results[[comp_name]] <- data.frame(
    comparison=comp_name,
    group_1=ct1,
    group_2=ct2,
    spots_group_1=n1,
    spots_group_2=n2,
    genes_tested=nrow(de),
    significant=nrow(de_sig),
    up=nrow(de_up),
    down=nrow(de_down),
    lncRNA_significant=sum(
      de_sig$gene_type=="lncRNA"
    ),
    lncRNA_up=nrow(lnc_up),
    lncRNA_down=nrow(lnc_down),
    stringsAsFactors=FALSE
  )
  
  # ==========================================================
  # VOLCANO GENERAL
  # ==========================================================
  
  volcano_df <- de
  
  volcano_df$plot_class <- factor(
    volcano_df$regulation,
    levels=c("NS","DOWN","UP")
  )
  
  label_up <- volcano_df %>%
    filter(regulation=="UP") %>%
    arrange(
      p_val_adj,
      desc(avg_log2FC)
    ) %>%
    slice_head(n=TOP_LABELS)
  
  label_down <- volcano_df %>%
    filter(regulation=="DOWN") %>%
    arrange(
      p_val_adj,
      avg_log2FC
    ) %>%
    slice_head(n=TOP_LABELS)
  
  label_df <- bind_rows(
    label_up,
    label_down
  )
  
  p_volcano <- ggplot(
    volcano_df,
    aes(
      x=avg_log2FC,
      y=neg_log10_padj,
      color=plot_class
    )
  ) +
    geom_point(
      size=1.5,
      alpha=0.70
    ) +
    geom_vline(
      xintercept=c(
        -LOG2FC_THRESHOLD,
        LOG2FC_THRESHOLD
      ),
      linetype="dashed",
      color="grey40"
    ) +
    geom_hline(
      yintercept=-log10(PADJ_THRESHOLD),
      linetype="dashed",
      color="grey40"
    ) +
    geom_text_repel(
      data=label_df,
      aes(
        x=avg_log2FC,
        y=neg_log10_padj,
        label=gene
      ),
      inherit.aes=FALSE,
      size=3,
      max.overlaps=Inf,
      box.padding=0.4,
      point.padding=0.2,
      min.segment.length=0
    ) +
    scale_color_manual(
      values=c(
        "NS"=COLOR_NS,
        "DOWN"=COLOR_DOWN,
        "UP"=COLOR_UP
      ),
      labels=c(
        "NS"="Not significant",
        "DOWN"="Down",
        "UP"="Up"
      ),
      drop=FALSE
    ) +
    labs(
      title=paste0(ct1," vs ",ct2),
      subtitle=paste0(
        "FC ≥ ",
        FC_LINEAR,
        " | FDR < ",
        PADJ_THRESHOLD
      ),
      x=paste0(
        "log2FC (",
        ct1,
        " vs ",
        ct2,
        ")"
      ),
      y="-log10 adjusted p-value",
      color=NULL
    ) +
    theme_classic() +
    theme(
      plot.title=element_text(
        hjust=0.5,
        face="bold"
      ),
      plot.subtitle=element_text(
        hjust=0.5
      )
    )
  
  # ==========================================================
  # PIE GENERAL
  # ==========================================================
  
  p_pie <- make_pie(
    n_up=nrow(de_up),
    n_down=nrow(de_down),
    title="Significant DEGs"
  )
  
  p_volcano_combined <- (
    p_volcano |
      p_pie
  ) +
    plot_layout(
      widths=c(3.2,1.2)
    )
  
  ggsave(
    filename=file.path(
      VOLCANO_DIR,
      paste0(
        "Volcano_Pie_",
        comp_name,
        ".png"
      )
    ),
    plot=p_volcano_combined,
    width=12,
    height=7,
    dpi=300,
    bg="white"
  )
  
  if(
    SHOW_VOLCANO_PLOTS &&
    k <= N_VOLCANO_PREVIEW
  ){
    print(p_volcano_combined)
  }
  
  # ==========================================================
  # VOLCANO lncRNA + PIE
  # ==========================================================
  
  if(nrow(de_lnc)>0){
    
    de_lnc$plot_class <- factor(
      de_lnc$regulation,
      levels=c("NS","DOWN","UP")
    )
    
    label_lnc_up <- de_lnc %>%
      filter(regulation=="UP") %>%
      arrange(
        p_val_adj,
        desc(avg_log2FC)
      ) %>%
      slice_head(n=TOP_LABELS)
    
    label_lnc_down <- de_lnc %>%
      filter(regulation=="DOWN") %>%
      arrange(
        p_val_adj,
        avg_log2FC
      ) %>%
      slice_head(n=TOP_LABELS)
    
    label_lnc <- bind_rows(
      label_lnc_up,
      label_lnc_down
    )
    
    p_volcano_lnc <- ggplot(
      de_lnc,
      aes(
        x=avg_log2FC,
        y=neg_log10_padj,
        color=plot_class
      )
    ) +
      geom_point(
        size=2,
        alpha=0.75
      ) +
      geom_vline(
        xintercept=c(
          -LOG2FC_THRESHOLD,
          LOG2FC_THRESHOLD
        ),
        linetype="dashed",
        color="grey40"
      ) +
      geom_hline(
        yintercept=-log10(PADJ_THRESHOLD),
        linetype="dashed",
        color="grey40"
      ) +
      geom_text_repel(
        data=label_lnc,
        aes(
          x=avg_log2FC,
          y=neg_log10_padj,
          label=gene
        ),
        inherit.aes=FALSE,
        size=3,
        max.overlaps=Inf,
        box.padding=0.4,
        point.padding=0.2,
        min.segment.length=0
      ) +
      scale_color_manual(
        values=c(
          "NS"=COLOR_NS,
          "DOWN"=COLOR_DOWN,
          "UP"=COLOR_UP
        ),
        labels=c(
          "NS"="Not significant",
          "DOWN"="Down",
          "UP"="Up"
        ),
        drop=FALSE
      ) +
      labs(
        title=paste0(
          "lncRNA: ",
          ct1,
          " vs ",
          ct2
        ),
        subtitle=paste0(
          "FC ≥ ",
          FC_LINEAR,
          " | FDR < ",
          PADJ_THRESHOLD
        ),
        x="log2 Fold Change",
        y="-log10 adjusted p-value",
        color=NULL
      ) +
      theme_classic() +
      theme(
        plot.title=element_text(
          hjust=0.5,
          face="bold"
        ),
        plot.subtitle=element_text(
          hjust=0.5
        )
      )
    
    p_pie_lnc <- make_pie(
      n_up=nrow(lnc_up),
      n_down=nrow(lnc_down),
      title="Significant lncRNAs"
    )
    
    p_volcano_lnc_combined <- (
      p_volcano_lnc |
        p_pie_lnc
    ) +
      plot_layout(
        widths=c(3.2,1.2)
      )
    
    ggsave(
      filename=file.path(
        VOLCANO_LNC_DIR,
        paste0(
          "Volcano_lncRNA_Pie_",
          comp_name,
          ".png"
        )
      ),
      plot=p_volcano_lnc_combined,
      width=12,
      height=7,
      dpi=300,
      bg="white"
    )
    
    if(
      SHOW_VOLCANO_PLOTS &&
      k <= N_VOLCANO_PREVIEW
    ){
      print(p_volcano_lnc_combined)
    }
  }
  
  all_de_results[[comp_name]] <- de
  
  cat(
    "Significativos:",
    nrow(de_sig),
    "| UP:",
    nrow(de_up),
    "| DOWN:",
    nrow(de_down),
    "| lncRNA UP:",
    nrow(lnc_up),
    "| lncRNA DOWN:",
    nrow(lnc_down),
    "\n"
  )
}

# ============================================================
# UNIR RESULTADOS PAIRWISE
# ============================================================

if(length(all_de_results)==0){
  stop("No se generaron resultados de DE.")
}

all_de_df <- bind_rows(
  all_de_results,
  .id="comparison"
)

all_sig <- all_de_df %>%
  filter(regulation!="NS")

all_up <- all_sig %>%
  filter(regulation=="UP")

all_down <- all_sig %>%
  filter(regulation=="DOWN")

all_lnc_sig <- all_sig %>%
  filter(gene_type=="lncRNA")

all_lnc_up <- all_lnc_sig %>%
  filter(regulation=="UP")

all_lnc_down <- all_lnc_sig %>%
  filter(regulation=="DOWN")

write.csv(
  all_de_df,
  file.path(
    DE_DIR,
    "ALL_Differential_Expression.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_sig,
  file.path(
    DE_DIR,
    "ALL_Significant_DE_Genes.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_up,
  file.path(
    DE_DIR,
    "ALL_UP_Genes.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_down,
  file.path(
    DE_DIR,
    "ALL_DOWN_Genes.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_lnc_sig,
  file.path(
    DE_DIR,
    "ALL_Significant_lncRNAs.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_lnc_up,
  file.path(
    DE_DIR,
    "ALL_UP_lncRNAs.csv"
  ),
  row.names=FALSE
)

write.csv(
  all_lnc_down,
  file.path(
    DE_DIR,
    "ALL_DOWN_lncRNAs.csv"
  ),
  row.names=FALSE
)

de_summary <- bind_rows(
  summary_results
)

write.csv(
  de_summary,
  file.path(
    DE_DIR,
    "Differential_Expression_Summary.csv"
  ),
  row.names=FALSE
)

# ============================================================
# DE GLOBAL
# CADA CELL TYPE VS TODOS LOS DEMAS
# ============================================================

cat("\n============================================\n")
cat("DE GLOBAL: CADA CELL TYPE VS RESTO\n")
cat("============================================\n")

global_results <- list()

for(ct in cell_types){
  
  cat(
    "\nGlobal:",
    ct,
    "vs resto\n"
  )
  
  de_global <- FindMarkers(
    obj,
    ident.1=ct,
    ident.2=NULL,
    assay="RNA",
    test.use=TEST_USE,
    min.pct=MIN_PCT,
    logfc.threshold=0,
    only.pos=FALSE
  )
  
  if(nrow(de_global)==0){
    next
  }
  
  de_global <- de_global %>%
    rownames_to_column("gene")
  
  fc_col <- intersect(
    c("avg_log2FC","avg_logFC"),
    colnames(de_global)
  )[1]
  
  if(is.na(fc_col)){
    stop("No se encontro fold-change en DE global.")
  }
  
  if(fc_col!="avg_log2FC"){
    colnames(de_global)[
      colnames(de_global)==fc_col
    ] <- "avg_log2FC"
  }
  
  de_global <- de_global %>%
    mutate(
      cell_type=ct,
      
      gene_type=classify_gene(gene),
      
      regulation=case_when(
        
        p_val_adj < PADJ_THRESHOLD &
          avg_log2FC >= LOG2FC_THRESHOLD
        ~ "UP",
        
        p_val_adj < PADJ_THRESHOLD &
          avg_log2FC <= -LOG2FC_THRESHOLD
        ~ "DOWN",
        
        TRUE ~ "NS"
      ),
      
      neg_log10_padj=
        -log10(p_val_adj + 1e-300)
    )
  
  global_results[[ct]] <- de_global
}

global_de <- bind_rows(global_results)

write.csv(
  global_de,
  file.path(
    GLOBAL_DIR,
    "GLOBAL_All_CellTypes_vs_Rest.csv"
  ),
  row.names=FALSE
)

global_sig <- global_de %>%
  filter(regulation!="NS")

write.csv(
  global_sig,
  file.path(
    GLOBAL_DIR,
    "GLOBAL_Significant_All_CellTypes_vs_Rest.csv"
  ),
  row.names=FALSE
)

# ============================================================
# VOLCANO GLOBAL
# ============================================================

global_volcano <- global_de

global_volcano$plot_class <- factor(
  global_volcano$regulation,
  levels=c("NS","DOWN","UP")
)

global_label_up <- global_volcano %>%
  filter(regulation=="UP") %>%
  group_by(cell_type) %>%
  arrange(
    p_val_adj,
    desc(avg_log2FC),
    .by_group=TRUE
  ) %>%
  slice_head(n=2) %>%
  ungroup()

global_label_down <- global_volcano %>%
  filter(regulation=="DOWN") %>%
  group_by(cell_type) %>%
  arrange(
    p_val_adj,
    avg_log2FC,
    .by_group=TRUE
  ) %>%
  slice_head(n=2) %>%
  ungroup()

global_labels <- bind_rows(
  global_label_up,
  global_label_down
)

global_labels$label <- paste0(
  global_labels$gene,
  "\n",
  global_labels$cell_type
)

p_global_volcano <- ggplot(
  global_volcano,
  aes(
    x=avg_log2FC,
    y=neg_log10_padj,
    color=plot_class
  )
) +
  geom_point(
    size=1.1,
    alpha=0.45
  ) +
  geom_vline(
    xintercept=c(
      -LOG2FC_THRESHOLD,
      LOG2FC_THRESHOLD
    ),
    linetype="dashed",
    color="grey40"
  ) +
  geom_hline(
    yintercept=-log10(PADJ_THRESHOLD),
    linetype="dashed",
    color="grey40"
  ) +
  geom_text_repel(
    data=global_labels,
    aes(
      x=avg_log2FC,
      y=neg_log10_padj,
      label=label
    ),
    inherit.aes=FALSE,
    size=2.8,
    max.overlaps=Inf,
    box.padding=0.4,
    point.padding=0.2,
    min.segment.length=0
  ) +
  scale_color_manual(
    values=c(
      "NS"=COLOR_NS,
      "DOWN"=COLOR_DOWN,
      "UP"=COLOR_UP
    ),
    labels=c(
      "NS"="Not significant",
      "DOWN"="Down",
      "UP"="Up"
    ),
    drop=FALSE
  ) +
  labs(
    title=
      "Global Differential Expression Across All Cell Types",
    
    subtitle=paste0(
      "Each cell type vs all remaining cell types | FC ≥ ",
      FC_LINEAR,
      " | FDR < ",
      PADJ_THRESHOLD
    ),
    
    x="log2 Fold Change",
    y="-log10 adjusted p-value",
    color=NULL
  ) +
  theme_classic() +
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold",
      size=15
    ),
    plot.subtitle=element_text(
      hjust=0.5
    )
  )

global_up_n <- sum(
  global_volcano$regulation=="UP"
)

global_down_n <- sum(
  global_volcano$regulation=="DOWN"
)

p_global_pie <- make_pie(
  n_up=global_up_n,
  n_down=global_down_n,
  title="Global Significant DE"
)

p_global_combined <- (
  p_global_volcano |
    p_global_pie
) +
  plot_layout(
    widths=c(3.4,1.2)
  )

ggsave(
  filename=file.path(
    GLOBAL_DIR,
    "GLOBAL_Volcano_All_CellTypes_With_Pie.png"
  ),
  plot=p_global_combined,
  width=14,
  height=8,
  dpi=300,
  bg="white"
)

if(SHOW_VOLCANO_PLOTS){
  print(p_global_combined)
}

# ============================================================
# SELECCION GLOBAL DE TOP TRANSCRIPTOS
# ============================================================
#
# Solo genes significativos:
#
# FDR < 0.05
# |log2FC| >= log2(1.5)
#
# Un gen puede aparecer en varios cell types.
#
# Para cada gen conservamos UNA sola observacion:
# aquella con mayor |log2FC|.
# ============================================================

global_sig_heatmap <- global_de %>%
  filter(
    regulation!="NS"
  ) %>%
  mutate(
    abs_log2FC=abs(avg_log2FC)
  )

global_best_per_gene <- global_sig_heatmap %>%
  group_by(gene) %>%
  arrange(
    desc(abs_log2FC),
    p_val_adj,
    .by_group=TRUE
  ) %>%
  slice_head(n=1) %>%
  ungroup()

# ============================================================
# RANKING GLOBAL mRNA
# ============================================================

global_mrna_rank <- global_best_per_gene %>%
  filter(
    gene_type=="mRNA"
  ) %>%
  arrange(
    desc(abs_log2FC),
    p_val_adj
  )

# ============================================================
# RANKING GLOBAL lncRNA
# ============================================================

global_lnc_rank <- global_best_per_gene %>%
  filter(
    gene_type=="lncRNA"
  ) %>%
  arrange(
    desc(abs_log2FC),
    p_val_adj
  )

# ============================================================
# TOP PARA HEATMAP MIXTO
# ============================================================

top25_mrna <- global_mrna_rank %>%
  slice_head(
    n=TOP_MIXED_MRNA
  )

top25_lncRNA <- global_lnc_rank %>%
  slice_head(
    n=TOP_MIXED_LNCRNA
  )

# ============================================================
# TOP PARA HEATMAP SOLO mRNA
# ============================================================

top50_mrna <- global_mrna_rank %>%
  slice_head(
    n=TOP_ONLY_MRNA
  )

# ============================================================
# TOP PARA HEATMAP SOLO lncRNA
# ============================================================

top50_lncRNA <- global_lnc_rank %>%
  slice_head(
    n=TOP_ONLY_LNCRNA
  )

# ============================================================
# EXPORTAR RANKINGS
# ============================================================

write.csv(
  top25_mrna,
  file.path(
    HEATMAP_DIR,
    "Top25_Global_mRNA_MixedHeatmap.csv"
  ),
  row.names=FALSE
)

write.csv(
  top25_lncRNA,
  file.path(
    HEATMAP_DIR,
    "Top25_Global_lncRNA_MixedHeatmap.csv"
  ),
  row.names=FALSE
)

write.csv(
  top50_mrna,
  file.path(
    HEATMAP_DIR,
    "Top50_Global_mRNA.csv"
  ),
  row.names=FALSE
)

write.csv(
  top50_lncRNA,
  file.path(
    HEATMAP_DIR,
    "Top50_Global_lncRNA.csv"
  ),
  row.names=FALSE
)

# ============================================================
# MOSTRAR TOP EN CONSOLA
# ============================================================

cat("\n============================================\n")
cat("TOP 25 mRNAs - HEATMAP MIXTO\n")
cat("============================================\n")

print(
  top25_mrna[
    ,
    c(
      "gene",
      "cell_type",
      "regulation",
      "avg_log2FC",
      "p_val_adj"
    )
  ],
  row.names=FALSE
)

cat("\n============================================\n")
cat("TOP 25 lncRNAs - HEATMAP MIXTO\n")
cat("============================================\n")

print(
  top25_lncRNA[
    ,
    c(
      "gene",
      "cell_type",
      "regulation",
      "avg_log2FC",
      "p_val_adj"
    )
  ],
  row.names=FALSE
)

# ============================================================
# GENES DE LOS 3 HEATMAPS
# ============================================================

genes_heatmap_mixed_mrna <- unique(
  top25_mrna$gene
)

genes_heatmap_mixed_lnc <- unique(
  top25_lncRNA$gene
)

genes_heatmap_all <- unique(
  c(
    genes_heatmap_mixed_mrna,
    genes_heatmap_mixed_lnc
  )
)

genes_heatmap_mrna <- unique(
  top50_mrna$gene
)

genes_heatmap_lnc <- unique(
  top50_lncRNA$gene
)

cat("\n========== GENES PARA HEATMAPS ==========\n")

cat(
  "Heatmap mixto - mRNA:",
  length(genes_heatmap_mixed_mrna),
  "\n"
)

cat(
  "Heatmap mixto - lncRNA:",
  length(genes_heatmap_mixed_lnc),
  "\n"
)

cat(
  "Heatmap mixto total:",
  length(genes_heatmap_all),
  "\n"
)

cat(
  "Heatmap solo mRNA:",
  length(genes_heatmap_mrna),
  "\n"
)

cat(
  "Heatmap solo lncRNA:",
  length(genes_heatmap_lnc),
  "\n"
)

cat(
  "\nTranscriptos del heatmap mixto:\n"
)

print(
  table(
    ifelse(
      genes_heatmap_all %in% lnc_master,
      "lncRNA",
      "mRNA"
    )
  )
)

# ============================================================
# EXPRESION PROMEDIO EN TODOS LOS TIPOS CELULARES
# ============================================================

all_heatmap_genes <- unique(
  c(
    genes_heatmap_all,
    genes_heatmap_mrna,
    genes_heatmap_lnc
  )
)

all_heatmap_genes <- intersect(
  all_heatmap_genes,
  rownames(obj)
)

avg_expression <- AverageExpression(
  obj,
  assays="RNA",
  features=all_heatmap_genes,
  group.by="cell_type",
  layer="data",
  verbose=FALSE
)$RNA

avg_expression <- as.matrix(
  avg_expression
)

# ============================================================
# ORDEN DE CELL TYPES
# ============================================================

common_cell_types <- intersect(
  cell_types,
  colnames(avg_expression)
)

avg_expression <- avg_expression[
  ,
  common_cell_types,
  drop=FALSE
]

# ============================================================
# FUNCION HEATMAP
# ============================================================
#
# AUTOCONTENIDA:
# los colores tambien se definen dentro para evitar
# errores si se ejecuta esta seccion independientemente.
# ============================================================

make_global_heatmap <- function(
    genes,
    filename,
    title,
    show_gene_type=FALSE
){
  
  COLOR_UP_LOCAL <- "#B2182B"
  COLOR_DOWN_LOCAL <- "#2166AC"
  
  COLOR_MRNA_LOCAL <- "#2E8B57"
  COLOR_LNCRNA_LOCAL <- "#E67E22"
  
  ZSCORE_LOCAL <- 2.5
  
  genes <- unique(genes)
  
  genes <- intersect(
    genes,
    rownames(avg_expression)
  )
  
  if(length(genes)<2){
    stop(
      "No hay suficientes genes para ",
      filename
    )
  }
  
  # ==========================================================
  # MATRIZ
  # ==========================================================
  
  mat <- avg_expression[
    genes,
    ,
    drop=FALSE
  ]
  
  # ==========================================================
  # Z-SCORE POR GEN
  # ==========================================================
  
  mat_z <- t(
    scale(
      t(mat)
    )
  )
  
  mat_z[
    !is.finite(mat_z)
  ] <- 0
  
  mat_z[
    mat_z > ZSCORE_LOCAL
  ] <- ZSCORE_LOCAL
  
  mat_z[
    mat_z < -ZSCORE_LOCAL
  ] <- -ZSCORE_LOCAL
  
  # ==========================================================
  # ANOTACION mRNA / lncRNA
  # ==========================================================
  
  annotation_row <- NULL
  annotation_colors <- NULL
  
  if(show_gene_type){
    
    transcript_type <- ifelse(
      genes %in% lnc_master,
      "lncRNA",
      "mRNA"
    )
    
    annotation_row <- data.frame(
      Transcript=transcript_type,
      row.names=genes
    )
    
    annotation_colors <- list(
      Transcript=c(
        "mRNA"=COLOR_MRNA_LOCAL,
        "lncRNA"=COLOR_LNCRNA_LOCAL
      )
    )
  }
  
  # ==========================================================
  # TAMANO
  # ==========================================================
  
  image_height <- max(
    2200,
    length(genes)*52
  )
  
  # ==========================================================
  # PNG
  # ==========================================================
  
  png(
    filename=file.path(
      HEATMAP_DIR,
      filename
    ),
    width=3600,
    height=image_height,
    res=300
  )
  
  pheatmap(
    mat_z,
    
    color=colorRampPalette(
      c(
        COLOR_DOWN_LOCAL,
        "white",
        COLOR_UP_LOCAL
      )
    )(100),
    
    breaks=seq(
      -ZSCORE_LOCAL,
      ZSCORE_LOCAL,
      length.out=101
    ),
    
    cluster_rows=TRUE,
    cluster_cols=TRUE,
    
    border_color=NA,
    
    main=title,
    
    fontsize_row=9,
    fontsize_col=10,
    
    angle_col=45,
    
    legend=TRUE,
    
    annotation_row=annotation_row,
    
    annotation_colors=annotation_colors,
    
    annotation_names_row=TRUE
  )
  
  dev.off()
  
  cat(
    "Generado:",
    filename,
    "\n"
  )
}

# ============================================================
# GENERAR EXACTAMENTE 3 HEATMAPS
# ============================================================

cat("\n============================================\n")
cat("GENERANDO 3 HEATMAPS FINALES\n")
cat("============================================\n")

# ============================================================
# HEATMAP 1
# TOP 25 mRNA + TOP 25 lncRNA
# ============================================================

make_global_heatmap(
  genes=genes_heatmap_all,
  filename=
    "Heatmap_01_Top25_mRNA_Top25_lncRNA_AllCellTypes.png",
  title=
    "Top 25 mRNAs + Top 25 lncRNAs Across All Cell Types",
  show_gene_type=TRUE
)

# ============================================================
# HEATMAP 2
# TOP 50 mRNA
# ============================================================

make_global_heatmap(
  genes=genes_heatmap_mrna,
  filename=
    "Heatmap_02_Top50_mRNA_AllCellTypes.png",
  title=
    "Top 50 Differentially Expressed mRNAs Across All Cell Types",
  show_gene_type=FALSE
)

# ============================================================
# HEATMAP 3
# TOP 50 lncRNA
# ============================================================

make_global_heatmap(
  genes=genes_heatmap_lnc,
  filename=
    "Heatmap_03_Top50_lncRNA_AllCellTypes.png",
  title=
    "Top 50 Differentially Expressed lncRNAs Across All Cell Types",
  show_gene_type=FALSE
)

# ============================================================
# GUARDAR OBJETO
# ============================================================

OUTPUT_OBJECT <- file.path(
  OBJECTS_DIR,
  "obj_de_complete.rds"
)

saveRDS(
  obj,
  OUTPUT_OBJECT
)

# ============================================================
# RESUMEN FINAL
# ============================================================

cat("\n============================================\n")
cat("03_Differential_Expression COMPLETADO\n")
cat("============================================\n")

cat(
  "Fold-change:",
  FC_LINEAR,
  "\n"
)

cat(
  "log2FC threshold:",
  round(
    LOG2FC_THRESHOLD,
    3
  ),
  "\n"
)

cat(
  "FDR:",
  PADJ_THRESHOLD,
  "\n"
)

cat(
  "Tipos celulares:",
  length(cell_types),
  "\n"
)

cat(
  "Comparaciones pairwise:",
  length(comparisons),
  "\n"
)

cat(
  "lncRNAs detectados:",
  length(lnc_master),
  "\n"
)

cat("\nVOLCANO PAIRWISE:\n")

cat(
  "- Volcano general + pie UP/DOWN\n",
  "- Volcano lncRNA + pie UP/DOWN\n",
  sep=""
)

cat("\nVOLCANO GLOBAL:\n")

cat(
  "- GLOBAL_Volcano_All_CellTypes_With_Pie.png\n"
)

cat(
  "UP global:",
  global_up_n,
  "\n"
)

cat(
  "DOWN global:",
  global_down_n,
  "\n"
)

cat("\nHEATMAPS GENERADOS: EXACTAMENTE 3\n")

cat(
  "1. Top 25 mRNAs + Top 25 lncRNAs\n",
  "2. Top 50 mRNAs\n",
  "3. Top 50 lncRNAs\n",
  sep=""
)

cat("\nHEATMAP 1 - TRANSCRIPT TYPE:\n")

cat(
  "VERDE = mRNA\n",
  "NARANJA = lncRNA\n",
  sep=""
)

cat("\nESCALA DE EXPRESION:\n")

cat(
  "ROJO = mayor expresion relativa\n",
  "BLANCO = expresion intermedia\n",
  "AZUL = menor expresion relativa\n",
  "Z-score = -2.5 a +2.5\n",
  sep=""
)

cat("\nARCHIVOS HEATMAP:\n")

cat(
  "- Heatmap_01_Top25_mRNA_Top25_lncRNA_AllCellTypes.png\n",
  "- Heatmap_02_Top50_mRNA_AllCellTypes.png\n",
  "- Heatmap_03_Top50_lncRNA_AllCellTypes.png\n",
  sep=""
)

cat("\nResultados guardados en:\n")
cat(DE_DIR,"\n")

cat("\nObjeto guardado en:\n")
cat(OUTPUT_OBJECT,"\n")

cat("\n============================================\n")