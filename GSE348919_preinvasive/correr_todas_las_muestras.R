# =============================================================================
# CORRER LA DE ESPACIAL lncRNA / mRNA EN TODAS LAS MUESTRAS DE GSE348919
# =============================================================================
# 1. Corre DE_lncRNA_mRNA_espacial.R en cada carpeta GSM* (un proceso de R
#    por muestra: si una falla, las demás siguen). Log por muestra en logs/.
# 2. Consolida las tablas de todas las muestras en consolidado/ y busca
#    lncRNAs/mRNAs recurrentes (DE en varias muestras) y el linaje de las
#    regiones donde suben.
#
# USO (desde la terminal, en la carpeta GSE348919_spaceranger):
#   Rscript correr_todas_las_muestras.R                 # todas
#   Rscript correr_todas_las_muestras.R GSM10083686 ... # solo esas
#   Rscript correr_todas_las_muestras.R --saltar-hechas # omite las ya corridas
#   Rscript correr_todas_las_muestras.R --solo-consolidar
#
# NOTA: las regiones (clusters) se calculan por muestra, así que la "región 3"
# de una muestra no es la "región 3" de otra. La comparación entre muestras se
# hace por gen y por linaje dominante de la región, no por número de cluster.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})

base_dir <- path.expand("~/Desktop/LAB INMEGEN lncRNAs/Datasets/GSE348919_spaceranger")
script   <- file.path(base_dir, "DE_lncRNA_mRNA_espacial.R")
log_dir  <- file.path(base_dir, "logs")
cons_dir <- file.path(base_dir, "consolidado")
dir.create(log_dir, showWarnings = FALSE)
dir.create(file.path(cons_dir, "figuras"), showWarnings = FALSE, recursive = TRUE)

min_muestras_recurrente <- 3   # DE UP en al menos N muestras
top_n_heatmap           <- 40  # genes recurrentes en el heatmap


# -----------------------------------------------------------------------------
# 1. Muestras a correr
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
saltar_hechas   <- "--saltar-hechas" %in% args
solo_consolidar <- "--solo-consolidar" %in% args
pedidas <- grep("^GSM", args, value = TRUE)

muestras <- sort(basename(list.dirs(base_dir, recursive = FALSE)))
muestras <- muestras[grepl("^GSM", muestras) &
                     file.exists(file.path(base_dir, muestras, "filtered_feature_bc_matrix.h5"))]
if (length(pedidas) > 0) muestras <- intersect(muestras, pedidas)
rds_de <- function(m) file.path(base_dir, m, "DE_lncRNA_mRNA_output", paste0(m, "_seurat_DE.rds"))
message("Muestras encontradas: ", length(muestras), "\n  ", paste(muestras, collapse = ", "))


# -----------------------------------------------------------------------------
# 2. Correr el análisis por muestra
# -----------------------------------------------------------------------------
estado_file <- file.path(cons_dir, "estado_corridas.csv")
if (!solo_consolidar) {
  estado <- data.frame()
  for (m in muestras) {
    if (saltar_hechas && file.exists(rds_de(m))) {
      message(m, ": ya corrida, se omite")
      estado <- rbind(estado, data.frame(muestra = m, estado = "omitida", minutos = NA))
      next
    }
    message(format(Sys.time(), "%H:%M"), "  ", m, " ...")
    t0 <- Sys.time()
    log_f <- file.path(log_dir, paste0(m, ".log"))
    rc <- system2("Rscript", c(shQuote(script), m), stdout = log_f, stderr = log_f)
    min <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
    ok <- rc == 0 && file.exists(rds_de(m))
    message(sprintf("  %s: %s (%.1f min)%s", m, ifelse(ok, "OK", "FALLÓ"), min,
                    ifelse(ok, "", paste0(" -> revisar ", log_f))))
    estado <- rbind(estado, data.frame(muestra = m, estado = ifelse(ok, "OK", "FALLÓ"),
                                       minutos = min))
  }
  write.csv(estado, estado_file, row.names = FALSE)
  print(estado)
}


# -----------------------------------------------------------------------------
# 3. Consolidar tablas de todas las muestras
# -----------------------------------------------------------------------------
leer <- function(archivo) {
  bind_rows(lapply(muestras, function(m) {
    f <- file.path(base_dir, m, "DE_lncRNA_mRNA_output", "tablas", archivo)
    if (!file.exists(f)) return(NULL)
    d <- read.csv(f, check.names = FALSE)
    if (nrow(d) == 0) return(NULL)
    if ("cluster" %in% names(d)) d$cluster <- as.character(d$cluster)
    if ("region"  %in% names(d)) d$region  <- as.character(d$region)
    cbind(muestra = m, d)
  }))
}

resumen <- leer("05_resumen_conteos.csv")
if (is.null(resumen) || nrow(resumen) == 0) stop("No hay resultados para consolidar.")
de_lnc  <- leer("02_DE_lncRNAs_significativos.csv")
de_mrn  <- leer("03_DE_mRNAs_significativos.csv")
lin     <- leer("08_proporcion_linajes_por_region.csv")
hechas  <- unique(resumen$muestra)
message("\nConsolidando ", length(hechas), " muestras")

# Linaje dominante de cada región de cada muestra
lin_region <- resumen %>% select(muestra, cluster, linaje_region = linaje_principal,
                                 n_spots, mediana_UMIs)
de_lnc <- left_join(de_lnc, lin_region, by = c("muestra", "cluster"))
de_mrn <- left_join(de_mrn, lin_region, by = c("muestra", "cluster"))

write.csv(resumen, file.path(cons_dir, "01_resumen_regiones_todas.csv"), row.names = FALSE)
write.csv(de_lnc,  file.path(cons_dir, "02_DE_lncRNAs_todas.csv"), row.names = FALSE)
write.csv(de_mrn,  file.path(cons_dir, "03_DE_mRNAs_todas.csv"), row.names = FALSE)

# Resumen por muestra
por_muestra <- resumen %>% group_by(muestra) %>%
  summarise(n_regiones = n(),
            mediana_UMIs = round(weighted.mean(mediana_UMIs, n_spots)),
            n_spots = sum(n_spots)) %>%
  left_join(de_lnc %>% filter(grepl("_vs_resto$", contraste)) %>% group_by(muestra) %>%
              summarise(lncRNAs_DE = n_distinct(gene),
                        lncRNAs_UP = n_distinct(gene[direccion == "UP"])), by = "muestra") %>%
  left_join(de_mrn %>% filter(grepl("_vs_resto$", contraste)) %>% group_by(muestra) %>%
              summarise(mRNAs_DE = n_distinct(gene),
                        mRNAs_UP = n_distinct(gene[direccion == "UP"])), by = "muestra")
write.csv(por_muestra, file.path(cons_dir, "00_resumen_por_muestra.csv"), row.names = FALSE)
print(as.data.frame(por_muestra))


# -----------------------------------------------------------------------------
# 4. Genes recurrentes entre muestras
# -----------------------------------------------------------------------------
# Para cada gen: en cuántas muestras sube en alguna región (uno-vs-resto) y en
# qué linaje dominan esas regiones. Un lncRNA que sube en regiones del mismo
# linaje en varias pacientes es un candidato robusto.
recurrencia <- function(de) {
  de %>% filter(direccion == "UP", grepl("_vs_resto$", contraste)) %>%
    group_by(gene, muestra) %>% slice_max(avg_log2FC, n = 1, with_ties = FALSE) %>%
    group_by(gene) %>%
    summarise(n_muestras        = n_distinct(muestra),
              frac_muestras     = round(n_muestras / length(hechas), 2),
              log2FC_mediana    = round(median(avg_log2FC), 2),
              pct_region_med    = round(median(pct.1), 3),
              linaje_frecuente  = names(which.max(table(linaje_region))),
              frac_mismo_linaje = round(max(table(linaje_region)) / n(), 2),
              linajes           = paste(sort(unique(linaje_region)), collapse = "; "),
              muestras          = paste(sort(unique(muestra)), collapse = "; "),
              biotype_src       = first(biotype_src)) %>%
    arrange(desc(n_muestras), desc(frac_mismo_linaje), desc(log2FC_mediana))
}
rec_lnc <- recurrencia(de_lnc)
rec_mrn <- recurrencia(de_mrn)
write.csv(rec_lnc, file.path(cons_dir, "04_lncRNAs_recurrentes.csv"), row.names = FALSE)
write.csv(rec_mrn, file.path(cons_dir, "05_mRNAs_recurrentes.csv"), row.names = FALSE)

# lncRNAs recurrentes por linaje (candidatos linaje-específicos)
rec_lnc_lin <- de_lnc %>% filter(direccion == "UP", grepl("_vs_resto$", contraste)) %>%
  group_by(linaje_region, gene) %>%
  summarise(n_muestras = n_distinct(muestra), log2FC_mediana = round(median(avg_log2FC), 2),
            muestras = paste(sort(unique(muestra)), collapse = "; "), .groups = "drop") %>%
  filter(n_muestras >= min_muestras_recurrente) %>%
  arrange(linaje_region, desc(n_muestras), desc(log2FC_mediana))
write.csv(rec_lnc_lin, file.path(cons_dir, "06_lncRNAs_recurrentes_por_linaje.csv"), row.names = FALSE)

message(sprintf("lncRNAs UP en >= %d muestras: %d | mRNAs: %d", min_muestras_recurrente,
                sum(rec_lnc$n_muestras >= min_muestras_recurrente),
                sum(rec_mrn$n_muestras >= min_muestras_recurrente)))


# -----------------------------------------------------------------------------
# 5. Figuras consolidadas
# -----------------------------------------------------------------------------
fig <- function(p, archivo, w, h) ggsave(file.path(cons_dir, "figuras", archivo), p, width = w, height = h)
col_clase <- c(lncRNA = "#D55E00", mRNA = "#0072B2")
pal_lin <- c(Luminal_HR = "#E41A1C", Epitelial = "#FB9A99", Basal_mioepitelial = "#FF7F00",
             CAFs = "#A65628", PVL = "#80B1D3", Endotelial = "#377EB8",
             Adipocitos = "#FFD92F", Linfocitos_T = "#4DAF4A", Linfocitos_B = "#B2DF8A",
             Plasmablastos = "#1B9E77", Mieloides = "#984EA3", Mastocitos = "#F781BF",
             Indeterminado = "grey80")

# 5a. Genes DE por muestra
d <- por_muestra %>% select(muestra, lncRNAs_UP, mRNAs_UP) %>%
  pivot_longer(-muestra, names_to = "clase", values_to = "n") %>%
  mutate(clase = sub("s_UP", "", clase), n = replace_na(n, 0))
fig(ggplot(d, aes(muestra, n, fill = clase)) + geom_col() +
      facet_wrap(~clase, scales = "free_y", ncol = 1) +
      scale_fill_manual(values = col_clase, guide = "none") +
      labs(x = NULL, y = "Genes UP únicos (alguna región)", title = "Genes DE por muestra") +
      theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)),
    "01_genes_DE_por_muestra.pdf", 9, 6)

# 5b. Profundidad vs número de lncRNAs DE (para detectar sesgo por profundidad)
fig(ggplot(por_muestra, aes(mediana_UMIs, lncRNAs_UP, label = muestra)) +
      geom_point(colour = "#D55E00", size = 2.5) +
      ggrepel::geom_text_repel(size = 2.8) +
      labs(x = "Mediana de UMIs por spot", y = "lncRNAs UP únicos",
           title = "Profundidad de secuenciación vs lncRNAs DE") + theme_bw(),
    "02_profundidad_vs_lncRNAs_DE.pdf", 7, 5.5)

# 5c. Composición de linajes por muestra
if (!is.null(lin)) {
  d <- lin %>% group_by(muestra, linaje) %>% summarise(n = sum(n), .groups = "drop") %>%
    group_by(muestra) %>% mutate(prop = n / sum(n))
  pal <- pal_lin[intersect(names(pal_lin), unique(d$linaje))]
  fig(ggplot(d, aes(muestra, prop, fill = linaje)) + geom_col(colour = "white", linewidth = 0.2) +
        scale_fill_manual(values = pal) + scale_y_continuous(labels = scales::percent) +
        labs(x = NULL, y = "% de spots (linaje dominante relativo)", fill = "Linaje",
             title = "Composición de linajes por muestra") +
        theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)),
      "03_linajes_por_muestra.pdf", 10, 6)
}

# 5d. Heatmap gen x muestra de los lncRNAs / mRNAs más recurrentes
heat_rec <- function(de, rec, titulo, archivo) {
  g <- head(rec$gene[rec$n_muestras >= 2], top_n_heatmap)
  if (length(g) < 2) return(invisible(NULL))
  m <- de %>% filter(gene %in% g, direccion == "UP", grepl("_vs_resto$", contraste)) %>%
    group_by(gene, muestra) %>% summarise(fc = max(avg_log2FC), .groups = "drop") %>%
    pivot_wider(names_from = muestra, values_from = fc, values_fill = 0)
  mat <- as.matrix(m[, -1]); rownames(mat) <- m$gene
  mat <- mat[g, intersect(hechas, colnames(mat)), drop = FALSE]
  ann <- data.frame(linaje = rec$linaje_frecuente[match(g, rec$gene)], row.names = g)
  pdf(file.path(cons_dir, "figuras", archivo), width = 9, height = max(5, 0.16 * length(g) + 2.5))
  pheatmap(mat, cluster_cols = TRUE, cluster_rows = FALSE, fontsize_row = 7,
           annotation_row = ann, annotation_colors = list(linaje = pal_lin[unique(ann$linaje)]),
           color = colorRampPalette(c("white", "#FDBB84", "#B30000"))(100),
           main = titulo)
  dev.off()
}
heat_rec(de_lnc, rec_lnc, "lncRNAs recurrentes: max log2FC UP por muestra (0 = no DE)",
         "04_heatmap_lncRNAs_recurrentes.pdf")
heat_rec(de_mrn, rec_mrn, "mRNAs recurrentes: max log2FC UP por muestra (0 = no DE)",
         "05_heatmap_mRNAs_recurrentes.pdf")

# 5e. Recurrencia: cuántos genes son DE en 1, 2, ... muestras
d <- bind_rows(mutate(rec_lnc, clase = "lncRNA"), mutate(rec_mrn, clase = "mRNA")) %>%
  count(clase, n_muestras)
fig(ggplot(d, aes(factor(n_muestras), n, fill = clase)) + geom_col(position = "dodge") +
      scale_fill_manual(values = col_clase) + scale_y_log10() +
      labs(x = "Nº de muestras donde el gen es UP", y = "Nº de genes (escala log)", fill = NULL,
           title = "Recurrencia de genes DE entre muestras") + theme_bw(),
    "06_recurrencia_entre_muestras.pdf", 8, 5)

# 5f. lncRNAs recurrentes por linaje (top 8 por linaje)
if (nrow(rec_lnc_lin) > 0) {
  d <- rec_lnc_lin %>% group_by(linaje_region) %>%
    slice_max(n_muestras, n = 8, with_ties = FALSE) %>% ungroup() %>%
    mutate(etq = paste(gene, linaje_region, sep = "___"),
           etq = reorder(etq, n_muestras))
  fig(ggplot(d, aes(n_muestras, etq, fill = linaje_region)) + geom_col() +
        geom_text(aes(label = log2FC_mediana), hjust = -0.2, size = 2.5) +
        facet_wrap(~linaje_region, scales = "free_y") +
        scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
        scale_fill_manual(values = pal_lin, guide = "none") +
        labs(x = "Nº de muestras (número = log2FC mediano)", y = NULL,
             title = sprintf("lncRNAs UP en regiones del mismo linaje en >= %d muestras",
                             min_muestras_recurrente)) +
        theme_bw() + theme(axis.text.y = element_text(size = 7)),
      "07_lncRNAs_recurrentes_por_linaje.pdf", 13, 8)
}

message("\nListo. Consolidado en: ", cons_dir)
