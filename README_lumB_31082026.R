# ============================================================
# README - PIPELINE LUMINAL B
# ============================================================
#
# Proyecto:
# Spatial transcriptomics + lncRNAs en cáncer de mama Luminal B
#
# Carpeta principal:
# /Users/reginaduarterdz/Desktop/LAB INMEGEN lncRNAs/SCRIPT_LuminalB_Final
#
# IMPORTANTE:
# Ejecutar los scripts en orden.
# Cada script guarda sus propios resultados y objetos.
# ============================================================


# ============================================================
# SCRIPT 01 - QC Y NORMALIZACION
# ============================================================
#
# Objetivo:
# Control de calidad y normalización de las 15 secciones
# espaciales correspondientes a 5 pacientes Luminal B.
#
# Hace:
# - QC de spots
# - LogNormalize
# - selección de HVGs
# - ScaleData
# - PCA
#
# Output principal:
# objects/obj_qc_normalized.rds
#
# ============================================================


# ============================================================
# SCRIPT 02 - CLUSTERING Y ANOTACION CELULAR
# ============================================================
#
# Objetivo:
# Identificar estructura transcriptómica y asignar tipos
# celulares usando marcadores de referencia.
#
# Hace:
# - FindNeighbors
# - FindClusters
# - UMAP
# - FindAllMarkers
# - anotación biológica de clusters
#
# Metadata principal:
# seurat_clusters
# cell_type
#
# Output principal:
# objects/obj_annotated.rds
#
# ============================================================


# ============================================================
# SCRIPT 03 - EXPRESION DIFERENCIAL POR TIPO CELULAR
# ============================================================
#
# Objetivo:
# Caracterizar genes y lncRNAs diferencialmente expresados
# entre los tipos celulares identificados en Luminal B.
#
# Hace:
# - DE entre tipos celulares
# - identificación conservadora de lncRNAs
# - volcano plots
# - heatmaps:
#     1. mRNA + lncRNA
#     2. mRNA
#     3. lncRNA
#
# Colores DE:
# rojo = UP
# azul = DOWN
#
# ============================================================


# ============================================================
# SCRIPT 04 - MAPAS ESPACIALES
# ============================================================
#
# Objetivo:
# Generar anotación celular por spot y mapas espaciales
# sobre las imágenes histológicas originales.
#
# Hace:
# - lectura de coordenadas H5
# - alineación con imagen histológica
# - scoring de firmas celulares por spot
# - asignación de spatial_cell_type
# - mapas de tipos celulares
# - mapas de expresión espacial
#
# Metadata principal:
# spatial_cell_type
# spatial_celltype_score
# spatial_celltype_margin
#
# Output principal:
# objects/obj_spatial_complete.rds
#
# ============================================================


# ============================================================
# SCRIPT 05 - HEALTHY vs LUMINAL B
# ============================================================
#
# Objetivo:
# Comparar tejido mamario sano vs Luminal B por tipo celular
# utilizando pseudobulk a nivel de paciente.
#
# Healthy:
# 5 pacientes seleccionados del dataset HBCA
#
# Luminal B:
# 5 pacientes
#
# Tipos celulares compartidos:
# - Basal-Myoepithelial
# - Endothelial
# - Fibroblast
# - Luminal Epithelial
# - Memory B
# - Myeloid
#
# Metodo DE:
# edgeR quasi-likelihood pseudobulk
#
# Umbrales:
# FDR < 0.10
# |log2FC| >= 1.5
#
# Hace:
# - pseudobulk paciente x tipo celular
# - DE Healthy vs Luminal B
# - volcano plots
# - análisis de lncRNAs
# - 3 heatmaps
# - DotPlot Top 25 mRNA + Top 25 lncRNA
#
# Interpretación logFC:
# positivo = mayor expresión en Luminal B
#
# ============================================================


# ============================================================
# SCRIPT 06 - UMAP DE MARCADORES
# ============================================================
#
# Objetivo:
# Visualizar los principales mRNAs y lncRNAs sobre el UMAP
# de Luminal B.
#
# Hace:
# - selección automática de Top 5 lncRNAs
# - selección automática de Top 5 mRNAs
# - UMAP individual por gen
# - figura combinada Top 5 lncRNAs
# - figura combinada Top 5 mRNAs
# - UMAP de gen dominante (argmax)
#
# Output:
# 06_UMAP_Markers/
#
# ============================================================


# ============================================================
# ORDEN DEL PIPELINE
# ============================================================
#
# 01_QC_Normalization
#        |
#        v
# 02_CellType_Annotation
#        |
#        v
# 03_Differential_Expression
#        |
#        v
# 04_Spatial_Domain_Maps
#        |
#        v
# 05_Healthy_vs_LuminalB
#        |
#        v
# 06_UMAP_Markers
#
# ============================================================


# ============================================================
# OBJETOS PRINCIPALES
# ============================================================
#
# obj_qc_normalized.rds
#     QC + normalización
#
# obj_annotated.rds
#     clustering + cell_type
#
# obj_spatial_complete.rds
#     anotación espacial final por spot
#
# ============================================================


# ============================================================
# NOTA
# ============================================================
#
# Las tres secciones espaciales de cada paciente Luminal B
# corresponden al mismo bloque/paciente y NO se consideran
# réplicas biológicas independientes.
#
# En análisis pseudobulk, las secciones se agrupan utilizando
# patient_id para mantener al paciente como unidad biológica.
#
# ============================================================