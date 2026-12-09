# =============================================================================
# FIGURA 4: CARACTERIZACIÓN ESPACIAL Y CELULAR DEL lncRNA ASOCIADO A
# SENSIBILIDAD A LA QUIMIOTERAPIA NEOADYUVANTE (LINC02159)
# Proyecto: LINC02159_Erasmo
# =============================================================================
# Caracteriza dónde (espacio) y en qué linajes celulares se expresa el lncRNA
# de interés, lo compara con otros lncRNAs y, si la cohorte trae respuesta a
# la quimioterapia, compara sensibles vs resistentes con el PACIENTE como
# unidad de análisis.
#
# USO:  Rscript Fig4_LINC02159_espacial.R
#       (requiere haber corrido antes el pipeline de DE de la cohorte:
#        correr_todas_las_muestras.R, que genera regiones y linajes por spot)
#
# Secciones (actividad / panel):
#   0. Configuración
#   1. Paquetes y funciones
#   2. Muestras y metadatos clínicos (respuesta a QT neoadyuvante)
#   3. Verificación de detección del lncRNA ......... "¿la tecnología lo detecta?"
#   4. Datos por spot (linajes + expresión) ......... por muestra
#   5. Panel A: mapas de linajes celulares
#   6. Panel B: mapas del lncRNA (sensibles / resistentes)
#   7. Panel C: dot plot por linaje (nivel y % de spots con detección)
#   8. Panel D: heatmap lncRNA de interés vs otros lncRNAs por linaje
#   9. Panel E: sensibles vs resistentes por linaje (pseudobulk por paciente)
#  10. Descripción de los spots positivos (linaje, región y vecindario)
#  11. Reporte de limitaciones
#  12. sessionInfo
#
# NOTAS:
#  - Los conteos del lncRNA se leen del .h5 de Space Ranger, no del .rds: el
#    pipeline de DE descarta genes detectados en < 10 spots por muestra.
#  - En Visium cada spot mezcla varias células; el "linaje" es el linaje
#    dominante relativo del spot (firma con mayor z-score), no una célula.
# =============================================================================


# =============================================================================
# 0. CONFIGURACIÓN ------------------------------------------------------------
# =============================================================================
cohorte      <- "GSE348919"
cohorte_desc <- "GSE348919: Visium 3' poly-A, DCIS ER+ (preinvasivo), fresco congelado"
base_dir     <- "~/Desktop/LAB INMEGEN lncRNAs/Datasets/GSE348919_spaceranger"
out_dir      <- file.path(base_dir, "LINC02159_Erasmo_output")
rds_patron   <- "DE_lncRNA_mRNA_output/%s_seurat_DE.rds"   # %s = muestra
consolidado  <- file.path(base_dir, "consolidado/04_lncRNAs_recurrentes.csv")

# lncRNA de interés
gen_interes <- "LINC02159"

# Otros lncRNAs para comparar (panel D). Se usan los manuales + los top
# recurrentes del pipeline de DE. Cambiar por los lncRNAs DE entre sensibles
# y resistentes cuando se tengan.
lnc_comparar_manual <- c("GATA3-AS1")
n_lnc_recurrentes   <- 15

# Metadatos clínicos: CSV con columnas muestra,paciente y, si existe,
# respuesta ("Sensible" / "Resistente") y tratamiento. Sin columna respuesta,
# todas las muestras quedan como "sin_dato". NULL = una paciente por muestra.
metadata_csv <- file.path(base_dir, "metadata_clinica_GSE348919.csv")
grupos_resp  <- c("Sensible", "Resistente")

# Criterios para considerar que la tecnología detecta el lncRNA
min_spots_positivos  <- 100   # spots con >= 1 UMI en toda la cohorte
min_frac_muestras    <- 0.5   # fracción de muestras con >= 1 spot positivo
min_pacientes_grupo  <- 3     # pacientes por grupo para el panel E

spot_size <- 1.6              # tamaño de punto en los mapas (sin imagen)
# Paneles C y D: excluir spots sin linaje claro (suelen ser de baja
# profundidad, donde la normalización infla los pocos conteos)
excluir_indeterminado <- TRUE
set.seed(1234)


# =============================================================================
# 1. PAQUETES Y FUNCIONES -----------------------------------------------------
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
})

base_dir <- path.expand(base_dir)
out_dir  <- path.expand(out_dir)
for (d in c("tablas", "figuras/A_linajes", "figuras/B_mapas_lncRNA", "figuras/C_dotplot",
            "figuras/D_heatmap", "figuras/E_sensibles_resistentes", "figuras/deteccion",
            "figuras/spots_positivos"))
  dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)

guardar <- function(p, carpeta, archivo, w = 8, h = 6)
  ggsave(file.path(out_dir, "figuras", carpeta, archivo), p, width = w, height = h,
         limitsize = FALSE)

pal_lin <- c(Luminal_HR = "#E41A1C", Epitelial = "#FB9A99", Basal_mioepitelial = "#FF7F00",
             CAFs = "#A65628", PVL = "#80B1D3", Endotelial = "#377EB8",
             Adipocitos = "#FFD92F", Linfocitos_T = "#4DAF4A", Linfocitos_B = "#B2DF8A",
             Plasmablastos = "#1B9E77", Mieloides = "#984EA3", Mastocitos = "#F781BF",
             Indeterminado = "grey80")
pal_resp <- c(Sensible = "#1B9E77", Resistente = "#D95F02", sin_dato = "grey50")
pal_div  <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)

# Mapa por muestra: un panel por muestra con proporción real del tejido,
# unidos con patchwork. capas(df) devuelve las capas ggplot de cada panel.
mapas <- function(df, capas, titulo, subtitulo = NULL, ncol = 5) {
  ps <- lapply(levels(droplevels(df$muestra_f)), function(m) {
    d <- df[df$muestra_f == m, ]
    ggplot(d, aes(y, -x)) + capas(d) + coord_fixed() + labs(title = m) +
      theme_void() + theme(plot.title = element_text(size = 8, hjust = 0.5))
  })
  wrap_plots(ps, ncol = ncol, guides = "collect") +
    plot_annotation(title = titulo, subtitle = subtitulo)
}

# Conteos de unos genes, leídos del .h5 de Space Ranger (todos los spots)
leer_h5 <- function(muestra, genes) {
  m <- Read10X_h5(file.path(base_dir, muestra, "filtered_feature_bc_matrix.h5"))
  if (is.list(m)) m <- m[[1]]
  g <- intersect(genes, rownames(m))
  list(conteos = m[g, , drop = FALSE], nCount = Matrix::colSums(m))
}


# =============================================================================
# 2. MUESTRAS Y METADATOS CLÍNICOS --------------------------------------------
# =============================================================================
muestras <- sort(basename(list.dirs(base_dir, recursive = FALSE)))
muestras <- muestras[grepl("^GSM", muestras) &
                     file.exists(file.path(base_dir, muestras, sprintf(rds_patron, muestras)))]
message("Muestras con pipeline de DE: ", length(muestras))

if (!is.null(metadata_csv)) {
  meta <- read.csv(path.expand(metadata_csv), stringsAsFactors = FALSE)
  stopifnot(all(c("muestra", "paciente") %in% names(meta)))
  if (!"respuesta" %in% names(meta)) meta$respuesta <- "sin_dato"
  meta$respuesta[is.na(meta$respuesta) | meta$respuesta == ""] <- "sin_dato"
} else {
  meta <- data.frame(muestra = muestras, paciente = muestras, respuesta = "sin_dato")
}
meta <- meta[meta$muestra %in% muestras, ]
hay_respuesta <- all(grupos_resp %in% meta$respuesta)
write.csv(meta, file.path(out_dir, "tablas/00_metadatos_muestras.csv"), row.names = FALSE)

# lncRNAs a comparar
lnc_comparar <- lnc_comparar_manual
if (file.exists(consolidado)) {
  rec <- read.csv(consolidado)
  lnc_comparar <- c(lnc_comparar, head(rec$gene, n_lnc_recurrentes))
}
genes_lnc <- unique(c(gen_interes, setdiff(lnc_comparar, gen_interes)))


# =============================================================================
# 3. VERIFICACIÓN DE DETECCIÓN DEL lncRNA -------------------------------------
# =============================================================================
# Actividad: "Verificar que la tecnología permita detectar el lncRNA".
# Se cuentan spots con >= 1 UMI antes del QC, en el .h5 completo.
det <- bind_rows(lapply(muestras, function(m) {
  h <- leer_h5(m, genes_lnc)
  data.frame(muestra = m, gene = rownames(h$conteos), spots = ncol(h$conteos),
             spots_pos = Matrix::rowSums(h$conteos > 0), UMIs = Matrix::rowSums(h$conteos))
})) %>% mutate(pct_spots = 100 * spots_pos / spots)
write.csv(det, file.path(out_dir, "tablas/01_deteccion_por_muestra.csv"), row.names = FALSE)

det_gen <- filter(det, gene == gen_interes)
n_pos_total <- sum(det_gen$spots_pos)
frac_mues   <- mean(det_gen$spots_pos > 0)
detectable  <- n_pos_total >= min_spots_positivos && frac_mues >= min_frac_muestras
message(sprintf("%s: %d spots positivos de %d (%.2f%%), en %d/%d muestras -> %s",
                gen_interes, n_pos_total, sum(det_gen$spots),
                100 * n_pos_total / sum(det_gen$spots), sum(det_gen$spots_pos > 0),
                nrow(det_gen), ifelse(detectable, "DETECTABLE", "DETECCIÓN INSUFICIENTE")))

# Figura: % de spots con detección, lncRNA de interés vs comparación
d <- det %>% group_by(gene) %>%
  summarise(pct = 100 * sum(spots_pos) / sum(spots), .groups = "drop") %>%
  mutate(interes = gene == gen_interes)
p1 <- ggplot(d, aes(reorder(gene, pct), pct + 1e-3, fill = interes)) + geom_col() +
  coord_flip() + scale_y_log10() +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey60"), guide = "none") +
  labs(x = NULL, y = "% de spots con >= 1 UMI (escala log)",
       title = "Detección en toda la cohorte") + theme_bw()
p2 <- ggplot(det_gen, aes(muestra, spots_pos)) + geom_col(fill = "#B2182B") +
  geom_text(aes(label = spots_pos), vjust = -0.3, size = 3) +
  labs(x = NULL, y = "Spots positivos", title = paste(gen_interes, "por muestra")) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
guardar(p1 + p2, "deteccion", "00_deteccion_lncRNA.pdf", 14, 6)


# =============================================================================
# 4. DATOS POR SPOT (LINAJES + EXPRESIÓN) -------------------------------------
# =============================================================================
# Para cada muestra: metadatos del .rds (QC, región, linaje), coordenadas y
# expresión log-normalizada de los lncRNAs (conteos del .h5).
spots <- bind_rows(lapply(muestras, function(m) {
  obj <- readRDS(file.path(base_dir, m, sprintf(rds_patron, m)))
  md  <- obj[[]]
  xy  <- GetTissueCoordinates(obj)
  h   <- leer_h5(m, genes_lnc)
  bc  <- colnames(obj)
  cnt <- as.matrix(t(h$conteos[, bc, drop = FALSE]))
  expr <- log1p(1e4 * cnt / md$nCount_Spatial)
  colnames(cnt)  <- paste0("cnt__", colnames(cnt))
  colnames(expr) <- paste0("expr__", colnames(expr))
  rm(obj); gc(verbose = FALSE)
  data.frame(muestra = m, barcode = bc, x = xy[bc, "x"], y = xy[bc, "y"],
             region = as.character(md$region), linaje = as.character(md$linaje),
             compartimento = md$compartimento, nCount = md$nCount_Spatial,
             cnt, expr, check.names = FALSE)
})) %>% left_join(meta, by = "muestra")
spots$linaje <- factor(spots$linaje, levels = intersect(names(pal_lin), unique(spots$linaje)))
cnt_col  <- paste0("cnt__", gen_interes)
expr_col <- paste0("expr__", gen_interes)
spots$positivo <- spots[[cnt_col]] > 0
saveRDS(spots, file.path(out_dir, "tablas/02_spots_linaje_expresion.rds"))
message(sprintf("Spots tras QC: %d | positivos para %s: %d", nrow(spots), gen_interes,
                sum(spots$positivo)))

# Orden de las muestras: por grupo de respuesta
orden_m <- meta %>% arrange(factor(respuesta, levels = c(grupos_resp, "sin_dato")), muestra) %>%
  pull(muestra)
spots$muestra_f <- factor(paste0(spots$muestra, "\n", spots$respuesta),
                          levels = unique(paste0(orden_m, "\n",
                                                 meta$respuesta[match(orden_m, meta$muestra)])))


# =============================================================================
# 5. PANEL A: MAPAS DE LINAJES CELULARES --------------------------------------
# =============================================================================
pA <- mapas(spots, function(d) list(
  geom_point(aes(colour = linaje), size = spot_size * 0.5, stroke = 0),
  scale_colour_manual(values = pal_lin, limits = levels(spots$linaje), name = "Linaje dominante"),
  guides(colour = guide_legend(override.aes = list(size = 3)))),
  "A. Linajes celulares en el tejido")
guardar(pA, "A_linajes", "A_mapas_linajes.pdf", 18, 4 * ceiling(length(muestras) / 5))

# Composición de linajes por muestra
pA2 <- spots %>% count(muestra_f, linaje) %>% group_by(muestra_f) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(muestra_f, prop, fill = linaje)) + geom_col(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = pal_lin) + scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "% de spots", fill = "Linaje") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
guardar(pA2, "A_linajes", "A_proporcion_linajes.pdf", 12, 5.5)


# =============================================================================
# 6. PANEL B: MAPAS DEL lncRNA (SENSIBLES / RESISTENTES) ----------------------
# =============================================================================
# Con un gen disperso un gradiente de color no se ve: se marca cada spot
# positivo en rojo sobre el tejido en gris (tamaño = UMIs).
pB <- mapas(spots, function(d) list(
  geom_point(colour = "grey85", size = spot_size * 0.5, stroke = 0),
  geom_point(data = d[d$positivo, ], aes(size = .data[[cnt_col]]), colour = "#B2182B"),
  scale_size(range = c(1.5, 3.5), limits = c(1, max(1, max(spots[[cnt_col]]))), name = "UMIs")),
  sprintf("B. Distribución espacial de %s", gen_interes),
  sprintf("%d de %d spots con >= 1 UMI", sum(spots$positivo), nrow(spots)))
guardar(pB, "B_mapas_lncRNA", "B_mapas_lncRNA.pdf", 18, 4 * ceiling(length(muestras) / 5))

# Mismo mapa coloreando el linaje del spot positivo
if (any(spots$positivo)) {
  pB2 <- mapas(spots, function(d) list(
    geom_point(colour = "grey88", size = spot_size * 0.5, stroke = 0),
    geom_point(data = d[d$positivo, ], aes(fill = linaje), shape = 21, size = 2.8,
               colour = "black", stroke = 0.3),
    scale_fill_manual(values = pal_lin, limits = levels(spots$linaje), name = "Linaje del spot")),
    sprintf("Spots %s+ por linaje", gen_interes))
  guardar(pB2, "B_mapas_lncRNA", "B_mapas_lncRNA_por_linaje.pdf", 18,
          4 * ceiling(length(muestras) / 5))
}


# =============================================================================
# 7. PANEL C: DOT PLOT POR LINAJE ---------------------------------------------
# =============================================================================
# Nivel medio de expresión y % de spots con detección en cada linaje.
expr_cols <- paste0("expr__", genes_lnc)
expr_cols <- expr_cols[expr_cols %in% names(spots)]
spots_cd <- if (excluir_indeterminado) filter(spots, linaje != "Indeterminado") else spots
resumen_lin <- spots_cd %>% select(linaje, all_of(expr_cols)) %>%
  pivot_longer(-linaje, names_to = "gene", values_to = "expr") %>%
  mutate(gene = sub("^expr__", "", gene)) %>%
  group_by(gene, linaje) %>%
  summarise(media = mean(expr), pct = 100 * mean(expr > 0), n_spots = n(), .groups = "drop")
write.csv(resumen_lin, file.path(out_dir, "tablas/03_expresion_por_linaje.csv"), row.names = FALSE)

pC <- resumen_lin %>% filter(gene == gen_interes) %>%
  ggplot(aes(linaje, gene, size = pct, colour = media)) + geom_point() +
  scale_size(range = c(0.5, 8), name = "% spots") +
  scale_colour_gradient(low = "grey85", high = "#B2182B", name = "Expresión\nmedia") +
  labs(x = NULL, y = NULL, title = sprintf("C. %s por linaje", gen_interes)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
pC2 <- resumen_lin %>%
  mutate(gene = factor(gene, levels = rev(genes_lnc[genes_lnc %in% gene]))) %>%
  group_by(gene) %>% mutate(media_z = as.numeric(scale(media))) %>% ungroup() %>%
  ggplot(aes(linaje, gene, size = pct, colour = media_z)) + geom_point() +
  scale_size(range = c(0.3, 6), name = "% spots") +
  scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                         name = "Expresión\n(z por gen)") +
  labs(x = NULL, y = NULL, title = sprintf("%s y lncRNAs de comparación", gen_interes)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
guardar(pC / pC2 + plot_layout(heights = c(1, 5)), "C_dotplot", "C_dotplot_linajes.pdf", 9, 10)


# =============================================================================
# 8. PANEL D: HEATMAP lncRNA DE INTERÉS VS OTROS lncRNAs ----------------------
# =============================================================================
mk_mat <- function(var) {
  w <- resumen_lin %>% select(gene, linaje, all_of(var)) %>%
    pivot_wider(names_from = linaje, values_from = all_of(var), values_fill = 0)
  m <- as.matrix(w[, -1]); rownames(m) <- w$gene
  m[intersect(genes_lnc, rownames(m)), , drop = FALSE]
}
m_media <- mk_mat("media"); m_pct <- mk_mat("pct")
ann_row <- data.frame(tipo = ifelse(rownames(m_media) == gen_interes, "interés", "comparación"),
                      row.names = rownames(m_media))
ann_col <- list(tipo = c(`interés` = "#B2182B", `comparación` = "grey60"))
m_z <- t(scale(t(m_media))); m_z[is.na(m_z)] <- 0
pdf(file.path(out_dir, "figuras/D_heatmap/D_heatmap_lncRNAs_linaje.pdf"), 9, 7)
pheatmap(m_z, color = pal_div, cluster_cols = TRUE, cluster_rows = TRUE,
         annotation_row = ann_row, annotation_colors = ann_col,
         main = "D. Expresión media por linaje (z-score por gen)")
pheatmap(m_pct, color = colorRampPalette(c("white", "#FDBB84", "#B30000"))(100),
         cluster_cols = TRUE, cluster_rows = TRUE, display_numbers = TRUE, number_format = "%.1f",
         fontsize_number = 6, annotation_row = ann_row, annotation_colors = ann_col,
         main = "% de spots con detección por linaje")
dev.off()


# =============================================================================
# 9. PANEL E: SENSIBLES VS RESISTENTES (PACIENTE COMO UNIDAD) -----------------
# =============================================================================
# Pseudobulk por paciente y linaje: CPM = UMIs del lncRNA / UMIs totales de los
# spots de ese linaje x 1e6. Cada punto es un paciente, no un spot.
pb <- spots %>% group_by(paciente, respuesta, linaje) %>%
  summarise(n_spots = n(), umis = sum(.data[[cnt_col]]), total = sum(nCount),
            pct_pos = 100 * mean(positivo), .groups = "drop") %>%
  mutate(CPM = 1e6 * umis / total)
write.csv(pb, file.path(out_dir, "tablas/04_pseudobulk_paciente_linaje.csv"), row.names = FALSE)

n_pac <- meta %>% distinct(paciente, respuesta) %>% count(respuesta)
panelE_ok <- hay_respuesta && all(n_pac$n[n_pac$respuesta %in% grupos_resp] >= min_pacientes_grupo)

if (panelE_ok) {
  pruebas <- pb %>% filter(respuesta %in% grupos_resp) %>% group_by(linaje) %>%
    filter(n_distinct(respuesta) == 2) %>%
    summarise(p = wilcox.test(CPM ~ respuesta, exact = FALSE)$p.value,
              mediana_S = median(CPM[respuesta == grupos_resp[1]]),
              mediana_R = median(CPM[respuesta == grupos_resp[2]]), .groups = "drop") %>%
    mutate(p_ajustado = p.adjust(p, "BH"))
  write.csv(pruebas, file.path(out_dir, "tablas/05_sensibles_vs_resistentes.csv"), row.names = FALSE)
  subt <- "Wilcoxon por linaje (paciente como unidad), p ajustado BH"
} else {
  subt <- "SIN COMPARACIÓN: la cohorte no tiene pacientes sensibles y resistentes suficientes"
}
pE <- ggplot(pb, aes(respuesta, CPM, colour = respuesta)) +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~linaje, scales = "free_y", ncol = 5) +
  scale_colour_manual(values = pal_resp, guide = "none") +
  labs(x = NULL, y = sprintf("%s (CPM pseudobulk por paciente)", gen_interes),
       title = "E. Expresión por linaje: sensibles vs resistentes", subtitle = subt) +
  theme_bw()
if (panelE_ok) {
  et <- pruebas %>% mutate(lab = sprintf("p.adj = %.2g", p_ajustado))
  pE <- pE + geom_text(data = et, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE,
                       vjust = 1.5, size = 3)
}
guardar(pE, "E_sensibles_resistentes", "E_paciente_por_linaje.pdf", 16, 8)


# =============================================================================
# 10. DESCRIPCIÓN DE LOS SPOTS POSITIVOS --------------------------------------
# =============================================================================
pos <- filter(spots, positivo)
write.csv(select(pos, muestra, paciente, respuesta, barcode, region, linaje, compartimento,
                 all_of(cnt_col), nCount),
          file.path(out_dir, "tablas/06_spots_positivos.csv"), row.names = FALSE)

if (nrow(pos) > 0) {
  # 10a. ¿En qué linajes caen más spots positivos de lo esperado por azar?
  enr <- spots %>% count(linaje, name = "n_total") %>%
    left_join(count(pos, linaje, name = "n_pos"), by = "linaje") %>%
    mutate(n_pos = replace_na(n_pos, 0),
           esperado = nrow(pos) * n_total / nrow(spots),
           enriquecimiento = n_pos / esperado)
  enr$p_fisher <- sapply(seq_len(nrow(enr)), function(i) {
    a <- enr$n_pos[i]; b <- nrow(pos) - a
    c <- enr$n_total[i] - a; d <- nrow(spots) - nrow(pos) - c
    fisher.test(matrix(c(a, b, c, d), 2), alternative = "greater")$p.value
  })
  enr$p_ajustado <- p.adjust(enr$p_fisher, "BH")
  write.csv(enr, file.path(out_dir, "tablas/07_enriquecimiento_linaje_spots_positivos.csv"),
            row.names = FALSE)

  # 10b. Vecindario: linajes de los spots vecinos (anillo inmediato)
  vecinos <- bind_rows(lapply(split(spots, spots$muestra), function(s) {
    if (!any(s$positivo)) return(NULL)
    D <- as.matrix(dist(s[, c("x", "y")]))
    paso <- median(apply(D + diag(Inf, nrow(D)), 1, min))   # distancia entre spots
    bind_rows(lapply(which(s$positivo), function(i) {
      v <- setdiff(which(D[i, ] <= 1.5 * paso), i)
      data.frame(muestra = s$muestra[i], linaje = s$linaje[v])
    }))
  }))
  comp <- bind_rows(
    count(vecinos, linaje) %>% mutate(grupo = sprintf("Vecinos de spots %s+", gen_interes)),
    count(spots, linaje) %>% mutate(grupo = "Todo el tejido")) %>%
    group_by(grupo) %>% mutate(prop = n / sum(n)) %>% ungroup()
  write.csv(comp, file.path(out_dir, "tablas/08_vecindario_spots_positivos.csv"), row.names = FALSE)

  p10 <- (ggplot(enr, aes(reorder(linaje, enriquecimiento), enriquecimiento, fill = linaje)) +
            geom_col() + geom_hline(yintercept = 1, linetype = 2) +
            geom_text(aes(label = sprintf("%d/%.1f", n_pos, esperado)), hjust = -0.1, size = 2.8) +
            coord_flip() + scale_fill_manual(values = pal_lin, guide = "none") +
            scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
            labs(x = NULL, y = "Observado / esperado (etiqueta: obs/esp)",
                 title = sprintf("Linaje de los %d spots %s+", nrow(pos), gen_interes)) +
            theme_bw()) +
    (ggplot(comp, aes(grupo, prop, fill = linaje)) + geom_col(colour = "white", linewidth = 0.2) +
       scale_fill_manual(values = pal_lin) + scale_y_continuous(labels = scales::percent) +
       labs(x = NULL, y = "% de spots", fill = "Linaje", title = "Vecindario inmediato") +
       theme_bw() + theme(axis.text.x = element_text(angle = 20, hjust = 1)))
  guardar(p10, "spots_positivos", "spots_positivos_linaje_vecindario.pdf", 14, 6)
}


# =============================================================================
# 11. REPORTE DE LIMITACIONES -------------------------------------------------
# =============================================================================
# Observación de la figura: "En caso de no identificarse una cohorte adecuada,
# se deberán documentar las limitaciones y proponer alternativas de análisis."
lin_top <- if (nrow(pos) > 0) paste(head(arrange(enr, desc(n_pos))$linaje, 3), collapse = ", ") else "-"
rep <- c(
  sprintf("REPORTE FIGURA 4 - %s - %s", gen_interes, format(Sys.Date())),
  sprintf("Cohorte: %s", cohorte_desc),
  sprintf("Muestras analizadas: %d | spots tras QC: %d", length(muestras), nrow(spots)),
  "",
  "1. DETECCIÓN DEL lncRNA",
  sprintf("   Spots con >= 1 UMI (antes de QC): %d de %d (%.3f%%), en %d de %d muestras.",
          n_pos_total, sum(det_gen$spots), 100 * n_pos_total / sum(det_gen$spots),
          sum(det_gen$spots_pos > 0), nrow(det_gen)),
  sprintf("   Criterio: >= %d spots y >= %.0f%% de muestras con detección -> %s",
          min_spots_positivos, 100 * min_frac_muestras,
          ifelse(detectable, "CUMPLE", "NO CUMPLE (detección insuficiente)")),
  sprintf("   Linajes con más spots positivos: %s", lin_top),
  "",
  "2. RESPUESTA A QUIMIOTERAPIA NEOADYUVANTE",
  ifelse(hay_respuesta,
         sprintf("   Pacientes por grupo: %s", paste(n_pac$respuesta, n_pac$n, sep = "=", collapse = ", ")),
         paste0("   La cohorte NO tiene datos de respuesta: el panel E no incluye comparación.",
                if ("tratamiento" %in% names(meta))
                  paste0("\n   Tratamiento reportado por los autores: ",
                         paste(names(table(meta$tratamiento)), table(meta$tratamiento),
                               sep = " (n=", collapse = "); "), ")") else "")),
  ifelse(panelE_ok, "   Panel E: comparación realizada (paciente como unidad).",
         sprintf("   Panel E: no se cumple el mínimo de %d pacientes por grupo.", min_pacientes_grupo)),
  "",
  "3. INTERPRETACIÓN Y ALTERNATIVAS",
  if (!detectable) c(
    "   - Con esta tecnología el lncRNA no se detecta lo suficiente: los paneles B-D",
    "     describen pocos spots y no permiten conclusiones sobre su distribución.",
    "   - Visium 3' poly-A captura mal lncRNAs de baja abundancia y/o nucleares.",
    "   - Alternativas: (a) validar in situ con RNAscope en tumores sensibles y",
    "     resistentes; (b) cohortes espaciales con mayor sensibilidad o secuenciación",
    "     de transcrito completo; (c) usar bulk con respuesta a NAC para definir el",
    "     programa asociado al lncRNA y mapear esa firma en los datos espaciales.") else
    "   - La detección es suficiente para describir distribución y linajes.",
  if (!hay_respuesta)
    "   - Buscar cohortes espaciales luminal B con respuesta a NAC (sensibles y resistentes)."
)
writeLines(rep, file.path(out_dir, "REPORTE_limitaciones.txt"))
cat(rep, sep = "\n")


# =============================================================================
# 12. SESSIONINFO -------------------------------------------------------------
# =============================================================================
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Resultados en: ", out_dir)
