
if (!requireNamespace("pak", quietly = TRUE)) install.packages("pak")

if (!requireNamespace("qs", quietly = TRUE)) {
  remotes::install_github("traversc/qs")
}

pak::pak("xia-lab/MetaboAnalystR")



# 1. Cargamos los datos
#Definir carpeta de trabajo
setwd("/Users/lorenadiazmaestre/Desktop/")
# Cargamos los archivos
data_pos <- read.delim("m_MTBLS9283_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv")
data_neg <- read.delim("m_MTBLS9283_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv")
metadata <- read.delim("s_MTBLS9283.txt")

# 2. Preparar la matriz 
# Extraer los metabolitos
metabolites <- data_pos$metabolite_identification
# Seleccionar columnas de muestras
data_matrix <- data_pos[, 22:33]  # columnas de muestras según colnames(data_pos)
# Asignar nombres de metabolitos como fila
rownames(data_matrix) <- metabolites
# Verificar dimensiones
print(dim(data_matrix))

# 3. Arreglar nombres 
# Unificar formato: puntos -> guiones
colnames(data_matrix) <- gsub("\\.", "-", colnames(data_matrix))
# Pasar todo a minúsculas
colnames(data_matrix) <- tolower(colnames(data_matrix))
metadata$Sample.Name <- tolower(metadata$Sample.Name)

# 4. Alinear metadata con data_matrix
# Asegurarse de que las muestras coinciden
metadata_subset <- metadata[metadata$Sample.Name %in% colnames(data_matrix), ]
# Ordenar metadata para que coincida con columnas de data_matrix
metadata_subset <- metadata_subset[match(colnames(data_matrix), metadata_subset$Sample.Name), ]
# Crear factor con grupos experimentales
group <- as.factor(metadata_subset$Factor.Value.Treatment.)
# Verificar grupos
print(table(group)) 
print(levels(group))

# 5. Prepocesamiento
# Convertir a numérico 
data_matrix <- as.matrix(data_matrix)
mode(data_matrix) <- "numeric"
# Revisar NA
print(sum(is.na(data_matrix)))
# Log-transform 
data_matrix_log <- log2(data_matrix + 1)
# Eliminar metabolitos sin variación
data_matrix_filt <- data_matrix_log[
  apply(data_matrix_log, 1, sd, na.rm = TRUE) != 0,
]

# 6. Análisis estadístico 
# Verificar número de grupos
if(length(unique(group)) != 2){
  stop("Este pipeline usa t-test: necesitas exactamente 2 grupos")
}

group1 <- levels(group)[1]
group2 <- levels(group)[2]

pvals <- apply(data_matrix_filt, 1, function(x) {
  tryCatch({
    t.test(x ~ group)$p.value
  }, error = function(e) {
    NA
  })
})

p_adj <- p.adjust(pvals, method = "fdr")

# Fold change (log2)
log2FC <- apply(data_matrix_filt, 1, function(x) {
  mean(x[group == group1], na.rm = TRUE) - 
    mean(x[group == group2], na.rm = TRUE)
})

results <- data.frame(
  metabolite = rownames(data_matrix_filt),
  pvalue = pvals,
  pvalue_adj = p_adj,
  log2FC = log2FC
)

# Filtrar significativos
sig_metabolites <- results$metabolite[
  results$pvalue_adj < 0.05 & abs(results$log2FC) > 1
]

cat("Número de metabolitos significativos:", length(sig_metabolites), "\n")

# 7.Enriquecimiento de rutas metabólicas (ORA)
library(MetaboAnalystR)

# Lista completa (fondo)
all_metabolites <- rownames(data_matrix_filt)

# Inicializar objeto
mSet <- InitDataObjects("conc", "pathora", FALSE)
mSet <- SetPeakFormat(mSet, "name")

# Asignar TODOS los metabolitos (fondo)
mSet$dataSet$peakSet <- all_metabolites

# Mapping
mSet <- CrossReferencing(mSet, "name")
mSet <- CreateMappingResultTable(mSet)

# Ver mapping
print(head(mSet$dataSet$map.table))
cat("Metabolitos mapeados:", sum(!is.na(mSet$dataSet$map.table$hmdb)), "\n")

# Vector ORA (1 = significativo, 0 = no)
mSet$analSet$ora.vec <- ifelse(
  mSet$dataSet$peakSet %in% sig_metabolites, 1, 0
)

# Seleccionar base de datos (puedes cambiar a "kegg_pathway")
mSet <- SetCurrentMsetLib(mSet, "smpdb_pathway")

# Ejecutar ORA
mSet <- PerformPSEA(mSet, method = "ora")

# Resultados
ora_results <- mSet$analSet$ora.mat

# Filtrar pathways significativos
sig_pathways <- ora_results[ora_results$FDR < 0.05, ]

# Mostrar resultados
head(sig_pathways)

cat("Número de pathways significativos:", nrow(sig_pathways), "\n")
    