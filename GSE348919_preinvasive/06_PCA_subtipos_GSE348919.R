# =============================================================================
# PCA DE LAS SECCIONES DE GSE348919 COLOREADO POR SUBTIPO MOLECULAR
# =============================================================================
# Adaptación del script de PCA de las 15 secciones (5 pacientes x 3 cortes)
# a GSE348919, donde cada muestra GSM es UNA sección: no hay cortes repetidos
# por paciente, así que se quitan la forma por paciente, los polígonos por
# paciente y el R2 de paciente. En su lugar se colorea por subtipo y por
# genes clave (ESR1, ERBB2, ...).
#
# USO:  Rscript 06_PCA_subtipos_GSE348919.R
#       Requiere haber corrido antes 05_PAM50_AIMS_GSE348919.R.
#
# Secciones:
#   0. Configuración
#   1. Paquetes
#   2. Leer pseudobulks y subtipos
#   3. Conjuntos de genes (PAM50 y genes variables)
#   4. PCA, tablas y figuras por conjunto
#   5. Resumen
# =============================================================================


# =============================================================================
# 0. CONFIGURACIÓN ------------------------------------------------------------
# =============================================================================
base_dir <- "~/Desktop/LAB INMEGEN lncRNAs/Datasets/GSE348919_spaceranger"
DIR      <- file.path(base_dir, "PAM50_AIMS_output")    # salida de 05_PAM50_AIMS
EXPR     <- "expr_tumor_enriquecido.csv"                # o "expr_seccion_completa.csv"
SUBTIPOS <- "subtipos_consenso.csv"
SALIDA   <- file.path(base_dir, "PCA_subtipos")

# Etiqueta de subtipo para colorear: "PAM50_tum", "AIMS_tum", "PAM50_full",
# "AIMS_full" o "consenso" (en consenso se quita " (borde)").
COL_SUBTIPO <- "PAM50_tum"

ESCALAR    <- TRUE    # TRUE = cada gen con el mismo peso (varianza 1); FALSE = solo centrar
N_HVG      <- 2000    # genes más variables para el PCA "HVG"
MIN_LOGCPM <- 1       # media mínima de log2(CPM+1) para que un gen entre a los HVG
GENES_COLOR <- c("ESR1", "PGR", "ERBB2", "MKI67")   # genes para colorear el PCA

# Metadatos clínicos de los autores (referencia) y variables para colorear.
# "institucion" sirve para revisar efecto de lote (BCM vs MDACC).
metadata_clinica <- file.path(base_dir, "metadata_clinica_GSE348919.csv")
VARS_CLINICAS    <- c("HER2", "PR", "patologia", "institucion", "celulas_cancerosas")


# =============================================================================
# 1. PAQUETES -----------------------------------------------------------------
# =============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(factoextra); library(patchwork)
})
DIR <- path.expand(DIR); SALIDA <- path.expand(SALIDA)
dir.create(SALIDA, showWarnings = FALSE, recursive = TRUE)


# =============================================================================
# 2. LEER PSEUDOBULKS Y SUBTIPOS ----------------------------------------------
# =============================================================================
expr <- read.csv(file.path(DIR, EXPR), row.names = 1, check.names = FALSE)
expr <- as.matrix(expr[, !duplicated(colnames(expr))])
sub  <- read.csv(file.path(DIR, SUBTIPOS), stringsAsFactors = FALSE)
sub  <- sub[!duplicated(sub$section), ]; rownames(sub) <- sub$section
expr <- expr[, intersect(colnames(expr), rownames(sub))]
sub  <- sub[colnames(expr), ]
stopifnot(identical(rownames(sub), colnames(expr)))
cat("Secciones:", ncol(expr), "| genes:", nrow(expr), "\n")

sub$subtipo <- sub("  ?\\(borde\\)$", "", sub[[COL_SUBTIPO]])
sub$subtipo[is.na(sub$subtipo)] <- "sin_dato"

metadata_clinica <- path.expand(metadata_clinica)
if (file.exists(metadata_clinica)) {
  cl <- read.csv(metadata_clinica, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  cl <- cl[match(rownames(sub), cl$muestra), ]
  for (v in VARS_CLINICAS) sub[[v]] <- ifelse(is.na(cl[[v]]), "NA", cl[[v]])
  sub$paciente <- cl$paciente
} else VARS_CLINICAS <- character(0)


# =============================================================================
# 3. CONJUNTOS DE GENES -------------------------------------------------------
# =============================================================================
pam50 <- c("ACTR3B","ANLN","BAG1","BCL2","BIRC5","BLVRA","CCNB1","CCNE1","CDC20","CDC6","CDCA1","CDH3","CENPF","CEP55","CXXC5","EGFR","ERBB2","ESR1",
           "EXO1","FGFR4","FOXA1","FOXC1","GPR160","GRB7","KIF2C","KNTC2","KRT14","KRT17","KRT5","MAPT","MDM2","MELK","MIA","MKI67","MLPH","MMP11","MYBL2",
           "MYC","NAT1","ORC6L","PGR","PHGDH","PTTG1","RRM2","SFRP1","SLC39A6","TMEM45B","TYMS","UBE2C","UBE2T")
# Tres genes PAM50 cambiaron de nombre oficial: CDCA1 = NUF2, KNTC2 = NDC80, ORC6L = ORC6
alias <- c(CDCA1 = "NUF2", KNTC2 = "NDC80", ORC6L = "ORC6")
pam50 <- ifelse(pam50 %in% names(alias), alias[pam50], pam50)
g_pam <- intersect(pam50, rownames(expr))
cat("Genes PAM50 presentes:", length(g_pam), "de 50",
    if (length(g_pam) < 50) paste0("(faltan: ", paste(setdiff(pam50, g_pam), collapse = ", "), ")"), "\n")

# HVG: se quitan antes los genes casi no expresados (si no, dominan genes con
# 1-2 UMIs que varían por azar)
expresados <- rownames(expr)[rowMeans(expr) >= MIN_LOGCPM]
v <- apply(expr[expresados, ], 1, var)
g_hvg <- names(sort(v, decreasing = TRUE))[seq_len(min(N_HVG, length(v)))]
conjuntos <- list(PAM50 = g_pam, HVG = g_hvg)


# =============================================================================
# 4. PCA, TABLAS Y FIGURAS ----------------------------------------------------
# =============================================================================
hacer_pca <- function(genes) {
  m <- t(expr[genes, ]); m <- m[, apply(m, 2, var) > 0]
  prcomp(m, center = TRUE, scale. = ESCALAR)
}
# R2 ajustado: fracción de la varianza de un PC explicada por el subtipo,
# corregida por el número de grupos. 0 = nada, 1 = todo.
eta2 <- function(pc, f) {
  f <- factor(f); n <- length(pc); k <- nlevels(f)
  if (k < 2 || n <= k) return(NA)
  r2 <- 1 - sum(tapply(pc, f, function(z) sum((z - mean(z))^2))) / sum((pc - mean(pc))^2)
  max(0, 1 - (1 - r2) * (n - 1) / (n - k))
}

colores <- c(Basal = "#D55E00", Her2 = "#CC79A7", LumA = "#56B4E9", LumB = "#0072B2",
             Normal = "#999999", indeterminado = "black", sin_dato = "grey80")
tema <- theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))
resumen <- list()

for (nm in names(conjuntos)) {
  p  <- hacer_pca(conjuntos[[nm]]); ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  sc <- data.frame(seccion = rownames(p$x), PC1 = p$x[, 1], PC2 = p$x[, 2], PC3 = p$x[, 3],
                   subtipo = sub$subtipo, consenso = sub$consenso,
                   sub[, VARS_CLINICAS, drop = FALSE])
  write.csv(sc, file.path(SALIDA, paste0("PCA_", nm, "_scores.csv")), row.names = FALSE)
  write.csv(data.frame(PC = paste0("PC", seq_along(ve)), varianza_pct = round(ve, 2),
                       acumulada_pct = round(cumsum(ve), 2)),
            file.path(SALIDA, paste0("PCA_", nm, "_varianza.csv")), row.names = FALSE)
  carg <- p$rotation[, 1:2]; carg <- carg[order(-abs(carg[, 1])), ]
  write.csv(round(carg, 4), file.path(SALIDA, paste0("PCA_", nm, "_loadings_PC1_PC2.csv")))
  resumen[[nm]] <- data.frame(conjunto = nm, genes = nrow(p$rotation),
                              var_PC1 = round(ve[1], 1), var_PC2 = round(ve[2], 1),
                              R2aj_subtipo_PC1 = round(eta2(sc$PC1, sc$subtipo), 2),
                              R2aj_subtipo_PC2 = round(eta2(sc$PC2, sc$subtipo), 2))
  # R2 de las variables clínicas (solo muestras con dato; "NA"/"Sin datos" fuera)
  for (v in VARS_CLINICAS) {
    ok <- !sc[[v]] %in% c("NA", "Sin datos")
    resumen[[nm]][[paste0("R2aj_", v, "_PC1")]] <- round(eta2(sc$PC1[ok], sc[[v]][ok]), 2)
    resumen[[nm]][[paste0("R2aj_", v, "_PC2")]] <- round(eta2(sc$PC2[ok], sc[[v]][ok]), 2)
  }
  ejes <- list(xlab(sprintf("PC1 (%.1f%% de la varianza)", ve[1])),
               ylab(sprintf("PC2 (%.1f%% de la varianza)", ve[2])))
  etiqueta <- geom_text_repel(aes(label = sub("^GSM1008", "", seccion)), size = 3,
                              show.legend = FALSE, colour = "grey20")

  # (a) coloreado por subtipo
  g1 <- ggplot(sc, aes(PC1, PC2, colour = subtipo)) + geom_point(size = 4) + etiqueta +
    scale_colour_manual(values = colores, name = paste0("Subtipo (", COL_SUBTIPO, ")")) + ejes + tema +
    labs(title = paste0("PCA (", nm, "): color = subtipo"),
         subtitle = sprintf("%d genes, n = %d secciones. R2 ajustado del subtipo: PC1 %.2f, PC2 %.2f",
                            resumen[[nm]]$genes, nrow(sc), resumen[[nm]]$R2aj_subtipo_PC1,
                            resumen[[nm]]$R2aj_subtipo_PC2))
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_subtipo.png")), g1, width = 8.5, height = 6.5, dpi = 200)

  # (b) coloreado por el consenso (incluye "(borde)" e "indeterminado")
  g2 <- ggplot(sc, aes(PC1, PC2, colour = consenso)) + geom_point(size = 4) + etiqueta + ejes + tema +
    labs(title = paste0("PCA (", nm, "): color = consenso PAM50/AIMS"), colour = "Consenso")
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_consenso.png")), g2, width = 8.5, height = 6.5, dpi = 200)

  # (b2) coloreado por cada variable clínica de los autores (referencia)
  if (length(VARS_CLINICAS) > 0) {
    pcl <- lapply(VARS_CLINICAS, function(v)
      ggplot(sc, aes(PC1, PC2, colour = .data[[v]])) + geom_point(size = 3.5) + etiqueta +
        ejes + tema + labs(title = v, colour = NULL) +
        scale_colour_manual(values = c(pos = "#B2182B", neg = "#2166AC", Yes = "#B2182B",
                                       No = "#2166AC", `NA` = "grey70", `Sin datos` = "grey70",
                                       DCIS = "#56B4E9", `DCIS-IDC` = "#D55E00",
                                       BCM = "#009E73", MDACC = "#E69F00")))
    ggsave(file.path(SALIDA, paste0("PCA_", nm, "_clinica.png")),
           wrap_plots(pcl, ncol = 3) +
             plot_annotation(title = paste0("PCA (", nm, ") coloreado por la clínica de los autores")),
           width = 16, height = 10, dpi = 200)
  }

  # (c) coloreado por genes clave (log2 CPM + 1)
  gc <- intersect(GENES_COLOR, rownames(expr))
  pg <- lapply(gc, function(g) {
    d <- cbind(sc, valor = expr[g, sc$seccion])
    ggplot(d, aes(PC1, PC2, colour = valor)) + geom_point(size = 3.5) +
      scale_colour_gradient(low = "grey85", high = "#B2182B", name = "log2\nCPM+1") +
      ejes + tema + labs(title = g)
  })
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_genes_clave.png")),
         wrap_plots(pg, ncol = 2), width = 11, height = 9, dpi = 200)

  # (d) varianza explicada (scree plot)
  k <- min(10, length(ve))
  g3 <- ggplot(data.frame(PC = factor(paste0("PC", 1:k), levels = paste0("PC", 1:k)), ve = ve[1:k]),
               aes(PC, ve)) + geom_col(fill = "grey40") +
    geom_text(aes(label = sprintf("%.1f", ve)), vjust = -0.4, size = 3) +
    labs(title = paste0("Varianza explicada (", nm, ")"), y = "% de la varianza", x = NULL) + tema
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_scree.png")), g3, width = 7, height = 4.5, dpi = 200)

  # (e) factoextra: genes que más aportan a PC1 y PC2
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_fviz_contrib_PC1.png")),
         fviz_contrib(p, choice = "var", axes = 1, top = 10) +
           labs(title = paste0("Top 10 genes que más aportan a PC1 (", nm, ")")),
         width = 7, height = 4.5, dpi = 200)
  ggsave(file.path(SALIDA, paste0("PCA_", nm, "_fviz_contrib_PC2.png")),
         fviz_contrib(p, choice = "var", axes = 2, top = 10) +
           labs(title = paste0("Top 10 genes que más aportan a PC2 (", nm, ")")),
         width = 7, height = 4.5, dpi = 200)

  # (f) solo PAM50: biplot y círculo de correlaciones
  if (nm == "PAM50") {
    ggsave(file.path(SALIDA, "PCA_PAM50_biplot.png"),
           fviz_pca_biplot(p, col.ind = sub$subtipo,
                           palette = unname(colores[sort(unique(sub$subtipo))]),
                           repel = TRUE, label = "var", col.var = "grey30", labelsize = 3,
                           legend.title = "Subtipo") +
             labs(title = "Biplot PAM50: secciones (color = subtipo) y genes (flechas)"),
           width = 9, height = 7, dpi = 200)
    ggsave(file.path(SALIDA, "PCA_PAM50_genes.png"),
           fviz_pca_var(p, col.var = "cos2", repel = TRUE, labelsize = 3) +
             labs(title = "Genes PAM50 sobre PC1 y PC2 (cos2 = qué tan bien los representan)"),
           width = 8, height = 7, dpi = 200)
  }
}


# =============================================================================
# 5. RESUMEN ------------------------------------------------------------------
# =============================================================================
resumen <- do.call(rbind, resumen); rownames(resumen) <- NULL
write.csv(resumen, file.path(SALIDA, "PCA_resumen.csv"), row.names = FALSE)
cat("\nResumen (R2aj: 0 = el subtipo no explica ese PC, 1 = lo explica todo):\n")
print(resumen, row.names = FALSE)
cat("\nSubtipos (", COL_SUBTIPO, "):\n"); print(table(sub$subtipo))
cat("\nFiguras y tablas en:", SALIDA, "\n")
