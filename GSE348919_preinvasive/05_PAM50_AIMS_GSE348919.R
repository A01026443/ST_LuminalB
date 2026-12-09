# =============================================================================
# PAM50 + AIMS SOBRE PSEUDOBULKS DE GSE348919 (DCIS ER+, Visium)
# =============================================================================
# Adaptación de CHECK_PAM50_AIMS_Re.R (a su vez del script de Xime,
# 05_PAM50_AIM_CHECK_XIME.R) para las muestras GSM de GSE348919.
# La clasificación (sección 4, subtipar) es la de Xime sin cambios.
#
# USO:  Rscript 05_PAM50_AIMS_GSE348919.R
#       Requiere haber corrido antes el pipeline de DE (correr_todas_las_muestras.R),
#       que deja por spot el QC y el linaje dominante en GSM.../*_seurat_DE.rds.
#
# Secciones:
#   0. Configuración
#   1. Paquetes
#   2. Muestras
#   3. Pseudobulks: sección completa y tumor enriquecido (log2 CPM + 1)
#   4. Subtipificación PAM50 y AIMS (función de Xime, sin cambios)
#   5. Tabla de consenso
#   6. Comparación con la clasificación clínica de los autores (IHC)
#   7. Tablas de apoyo (genes clave, genes PAM50 presentes)
#
# NOTA: PAM50 y AIMS se entrenaron en tumores invasivos (bulk). En DCIS y en
# pseudobulk espacial la clasificación es orientativa, no diagnóstica. La
# referencia es la clasificación clínica de los autores (ER/PR/HER2 por IHC):
# nuestra reclasificación se reporta como apoyo y se compara contra ella.
# =============================================================================


# =============================================================================
# 0. CONFIGURACIÓN ------------------------------------------------------------
# =============================================================================
base_dir   <- "~/Desktop/LAB INMEGEN lncRNAs/Datasets/GSE348919_spaceranger"
DIR        <- file.path(base_dir, "PAM50_AIMS_output")
rds_patron <- "DE_lncRNA_mRNA_output/%s_seurat_DE.rds"   # %s = muestra

# Spots que forman el pseudobulk "tumor enriquecido" (linaje dominante del
# pipeline de DE). Basal_mioepitelial queda fuera: en DCIS la capa
# mioepitelial sesgaría la clasificación hacia Basal.
linajes_tumor <- c("Luminal_HR", "Epitelial")
MIN_TUM <- 30   # mínimo de spots tumorales por sección para el pseudobulk enriquecido

# Metadatos clínicos reportados por los autores (referencia)
metadata_clinica <- file.path(base_dir, "metadata_clinica_GSE348919.csv")


# =============================================================================
# 1. PAQUETES -----------------------------------------------------------------
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(genefu)
  library(org.Hs.eg.db)
})
base_dir <- path.expand(base_dir); DIR <- path.expand(DIR)
dir.create(DIR, showWarnings = FALSE, recursive = TRUE)


# =============================================================================
# 2. MUESTRAS -----------------------------------------------------------------
# =============================================================================
muestras <- sort(basename(list.dirs(base_dir, recursive = FALSE)))
muestras <- muestras[grepl("^GSM", muestras) &
                     file.exists(file.path(base_dir, muestras, sprintf(rds_patron, muestras)))]
message("Muestras: ", length(muestras))


# =============================================================================
# 3. PSEUDOBULKS --------------------------------------------------------------
# =============================================================================
pseudobulk_corte <- function(X, cols) {          # suma de conteos -> log2(CPM + 1)
  s <- Matrix::rowSums(X[, cols, drop = FALSE]); log2(s / sum(s) * 1e6 + 1)
}

PB_FULL <- list(); PB_TUM <- list(); n_spots <- data.frame()
for (m in muestras) {
  X <- Read10X_h5(file.path(base_dir, m, "filtered_feature_bc_matrix.h5"))
  if (is.list(X)) X <- X[[1]]
  md <- readRDS(file.path(base_dir, m, sprintf(rds_patron, m)))[[]]   # spots tras QC
  ic <- rownames(md)
  it <- ic[md$linaje %in% linajes_tumor]
  PB_FULL[[m]] <- pseudobulk_corte(X, ic)
  if (length(it) >= MIN_TUM) PB_TUM[[m]] <- pseudobulk_corte(X, it) else
    message(m, ": solo ", length(it), " spots tumorales; no entra al pseudobulk enriquecido")
  n_spots <- rbind(n_spots, data.frame(section = m, spots_QC = length(ic), spots_tumor = length(it)))
}
escribir <- function(L, f) {
  m <- do.call(cbind, L); m <- m[!duplicated(rownames(m)), , drop = FALSE]
  write.csv(m, file.path(DIR, f))
}
escribir(PB_FULL, "expr_seccion_completa.csv"); escribir(PB_TUM, "expr_tumor_enriquecido.csv")
write.csv(n_spots, file.path(DIR, "spots_por_pseudobulk.csv"), row.names = FALSE)
cat("Pseudobulks: ", length(PB_FULL), " secciones completas, ", length(PB_TUM),
    " enriquecidas en tumor. Carpeta: ", DIR, "\n", sep = "")


# =============================================================================
# 4. SUBTIPIFICACIÓN PAM50 Y AIMS (función de Xime, sin cambios) -------------
# =============================================================================
data(pam50.robust)
data(pam50)

subtipar <- function(csv, tag) {
  expr <- read.csv(file.path(DIR, csv), row.names = 1, check.names = FALSE)
  ez <- mapIds(org.Hs.eg.db, keys = rownames(expr), column = "ENTREZID",
               keytype = "SYMBOL", multiVals = "first")
  keep <- !is.na(ez); expr <- expr[keep, ]; ez <- ez[keep]
  data_mat <- t(as.matrix(expr))                                  # muestras x genes
  annot <- data.frame(probe = rownames(expr), Gene.Symbol = rownames(expr),
                      EntrezGene.ID = as.integer(ez),
                      row.names = rownames(expr), stringsAsFactors = FALSE)
  pam50 <- molecular.subtyping("pam50", data_mat, annot, do.mapping = TRUE)
  aims  <- molecular.subtyping("AIMS",  data_mat, annot, do.mapping = TRUE)
  res <- data.frame(section = rownames(data_mat),
                    PAM50 = as.character(pam50$subtype),
                    AIMS  = as.character(aims$subtype),
                    stringsAsFactors = FALSE)
  if (!is.null(pam50$subtype.proba))
    res <- cbind(res, round(as.data.frame(pam50$subtype.proba), 3))
  write.csv(res, file.path(DIR, paste0("subtipos_", tag, ".csv")), row.names = FALSE)
  cat("\n===", tag, "===\n"); print(res); res
}
r_tum  <- subtipar("expr_tumor_enriquecido.csv", "tumor_enriquecido")
r_full <- subtipar("expr_seccion_completa.csv",  "seccion_completa")


# =============================================================================
# 5. TABLA DE CONSENSO --------------------------------------------------------
# =============================================================================
# Misma lógica que el bloque de Xime: si las 4 llamadas coinciden -> ese
# subtipo; si solo PAM50 y AIMS del tumor coinciden -> "(borde)"; si no,
# "indeterminado".
t <- r_tum; f <- r_full
tab <- data.frame(section = f$section,
                  PAM50_tum  = t$PAM50[match(f$section, t$section)],
                  AIMS_tum   = t$AIMS[match(f$section, t$section)],
                  PAM50_full = f$PAM50, AIMS_full = f$AIMS, stringsAsFactors = FALSE)
pc <- intersect(c("Basal", "Her2", "LumA", "LumB", "Normal"), names(t))
if (length(pc))
  tab$PAM50_proba_tum <- round(apply(t[match(f$section, t$section), pc, drop = FALSE], 1, max), 2)
consenso <- function(r) {
  calls <- unique(na.omit(as.character(r[c("PAM50_tum", "AIMS_tum", "PAM50_full", "AIMS_full")])))
  if (length(calls) == 1) return(calls)
  if (!is.na(r["PAM50_tum"]) && r["PAM50_tum"] == r["AIMS_tum"]) return(paste0(r["PAM50_tum"], " (borde)"))
  "indeterminado"
}
tab$consenso <- apply(tab, 1, consenso)
tab <- merge(tab, n_spots, by = "section")
write.csv(tab, file.path(DIR, "subtipos_consenso.csv"), row.names = FALSE)
cat("\n=== consenso ===\n"); print(tab, row.names = FALSE)
cat("\nResumen:\n"); print(table(tab$consenso))


# =============================================================================
# 6. COMPARACIÓN CON LA CLASIFICACIÓN CLÍNICA (IHC) ---------------------------
# =============================================================================
# Subtipo subrogado por IHC: HR+ (ER o PR +) y HER2. Sin Ki67 no se puede
# separar Luminal A de Luminal B por IHC.
if (file.exists(metadata_clinica)) {
  cl <- read.csv(metadata_clinica, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  ihc <- function(er, pr, her2) {
    if (is.na(er) || er == "Sin datos") return("Sin datos")
    hr <- if (er == "pos" || (!is.na(pr) && pr == "pos")) "HR+" else "HR-"
    h2 <- if (is.na(her2)) "HER2 NA" else if (her2 == "pos") "HER2+" else "HER2-"
    paste0(hr, "/", h2)
  }
  cl$subtipo_IHC <- mapply(ihc, cl$ER, cl$PR, cl$HER2)
  comp <- merge(cl[, c("muestra", "paciente", "patologia", "ER", "PR", "HER2", "subtipo_IHC",
                       "celulas_cancerosas", "institucion")],
                tab[, c("section", "PAM50_tum", "AIMS_tum", "PAM50_full", "AIMS_full", "consenso")],
                by.x = "muestra", by.y = "section")
  llamadas <- comp[, c("PAM50_tum", "AIMS_tum", "PAM50_full", "AIMS_full")]
  comp$n_llamadas_Her2    <- rowSums(llamadas == "Her2", na.rm = TRUE)
  comp$n_llamadas_luminal <- rowSums(llamadas == "LumA" | llamadas == "LumB", na.rm = TRUE)
  comp$ERBB2_log2CPM <- round(as.numeric(read.csv(file.path(DIR, "expr_tumor_enriquecido.csv"),
                                                  row.names = 1, check.names = FALSE)["ERBB2", comp$muestra]), 2)
  comp$concordancia <- with(comp, ifelse(
    subtipo_IHC == "Sin datos" | grepl("HER2 NA", subtipo_IHC), "sin referencia HER2",
    ifelse(grepl("HER2\\+", subtipo_IHC),
           ifelse(n_llamadas_Her2 > 0, "concordante (Her2)", "discordante: HER2+ sin llamada Her2"),
           ifelse(n_llamadas_luminal >= 2, "concordante (luminal)", "discordante: HR+/HER2- no luminal"))))
  comp$nota <- ifelse(comp$celulas_cancerosas %in% "No", "sin células cancerosas detectadas", "")
  write.csv(comp, file.path(DIR, "subtipos_vs_clinica.csv"), row.names = FALSE)
  cat("\n=== reclasificación vs clínica (referencia = IHC de los autores) ===\n")
  print(comp[, c("muestra", "paciente", "subtipo_IHC", "PAM50_tum", "AIMS_tum", "consenso",
                 "ERBB2_log2CPM", "concordancia", "nota")], row.names = FALSE)
}


# =============================================================================
# 7. TABLAS DE APOYO ----------------------------------------------------------
# =============================================================================
x <- read.csv(file.path(DIR, "expr_tumor_enriquecido.csv"), row.names = 1, check.names = FALSE)
g <- intersect(c("ESR1", "PGR", "ERBB2", "MKI67", "GATA3", "FOXA1", "KRT5", "KRT17"), rownames(x))
gk <- round(t(x[g, , drop = FALSE]), 2)      # log2(CPM + 1); comparar entre secciones
write.csv(gk, file.path(DIR, "genes_clave_por_corte.csv"))
cat("\n=== genes clave (log2 CPM+1, pseudobulk tumor enriquecido) ===\n"); print(gk)

aus <- tryCatch({
  m <- pam50.robust$centroids.map
  ez <- mapIds(org.Hs.eg.db, keys = rownames(x), column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")
  data.frame(gen_PAM50 = m$probe, presente = m$EntrezGene.ID %in% ez)
}, error = function(e) { message("No pude revisar los genes PAM50: ", conditionMessage(e)); NULL })
if (!is.null(aus)) {
  write.csv(aus, file.path(DIR, "PAM50_genes_presentes.csv"), row.names = FALSE)
  cat(sum(aus$presente), "de", nrow(aus), "genes PAM50 presentes. Ausentes:",
      paste(aus$gen_PAM50[!aus$presente], collapse = ", "), "\n")
}
writeLines(capture.output(sessionInfo()), file.path(DIR, "sessionInfo.txt"))
cat("\nArchivos en ", DIR, ":\n", paste0("  ", list.files(DIR), "\n"), sep = "")
