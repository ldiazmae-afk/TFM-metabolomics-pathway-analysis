# Librerias necesarias

# Cargar librerías
library(metabolomicsWorkbenchR)
library(SummarizedExperiment)
library(dplyr)
library(KEGGREST)
library(enrichmet)
library(ggplot2)


# Descardar dataset (Metabolomics Workbench) 

data_list <- do_query(
  context = "study",
  input_item = "study_id",
  input_value = "ST000291",
  output_item = "SummarizedExperiment"
)

se <- data_list[[1]]

se


# Funciones Auxiliares

## 2.1 Análisis diferencial (metabolitos significativos)
get_significant_metabolites <- function(se){
  
  mat <- as.matrix(assay(se))
  meta <- as.data.frame(colData(se))
  
  # detectar grupo
  group <- NULL
  for(col in colnames(meta)){
    vals <- as.factor(meta[[col]])
    if(length(unique(vals)) >= 2 && all(table(vals) >= 2)){
      group <- vals
      break
    }
  }
  
  if(is.null(group)){
    group <- factor(rep(c("A","B"), length.out = ncol(mat)))
  }
  
  # asegurar numérico
  mat <- apply(mat, 2, as.numeric)
  mat <- as.matrix(mat)
  
  # t-test
  pvals <- apply(mat, 1, function(x){
    tryCatch(t.test(x ~ group)$p.value, error = function(e) NA)
  })
  
  # fold change robusto
  g1 <- mat[, group == levels(group)[1], drop = FALSE]
  g2 <- mat[, group == levels(group)[2], drop = FALSE]
  
  fc <- (rowMeans(g2, na.rm = TRUE) + 1e-9) /
    (rowMeans(g1, na.rm = TRUE) + 1e-9)
  
  # nombres metabolitos
  if("refmet_name" %in% colnames(rowData(se))){
    metabolites <- rowData(se)$refmet_name
  } else if("metabolite_name" %in% colnames(rowData(se))){
    metabolites <- rowData(se)$metabolite_name
  } else {
    metabolites <- rownames(mat)
  }
  
  # construir tabla
  n <- min(length(metabolites), length(pvals), length(fc))
  
  res <- data.frame(
    metabolite = metabolites[1:n],
    pval = pvals[1:n],
    logFC = log2(fc[1:n])
  )
  
  res <- na.omit(res)
  res$padj <- p.adjust(res$pval, method = "BH")
  
  sig <- res %>% arrange(padj) %>% head(50)
  
  list(all = res, sig = sig)
}


## 2.2 Mapping a KEGG (metabolitos → IDs)
map_to_kegg <- function(names_vec){
  
  ids <- sapply(names_vec, function(name){
    tryCatch({
      res <- keggFind("compound", name)
      if(length(res) > 0){
        hit <- names(res)[1]
        if(grepl("cpd:", hit)){
          return(sub("cpd:", "", hit))
        }
      }
      NA
    }, error = function(e) NA)
  })
  
  unique(na.omit(ids))
}


## 2.3 Construcción de base de datos de pathways (KEGG)
get_pathways <- function(){
  
  pathways <- keggList("pathway", "hsa")
  pathway_ids <- names(pathways)[1:120]
  
  get_comp <- function(pid){
    tryCatch({
      info <- keggGet(pid)[[1]]
      if(!is.null(info$COMPOUND)){
        paste(sub("cpd:", "", names(info$COMPOUND)), collapse = ",")
      } else NA
    }, error = function(e) NA)
  }
  
  df <- data.frame(
    Pathway = pathway_ids,
    Metabolites = sapply(pathway_ids, get_comp),
    stringsAsFactors = FALSE
  )
  
  na.omit(df)
}



## 2.4 ORA (Over-Representation Analysis)
run_ORA <- function(sig_ids, pathways_df){
  
  if(length(sig_ids) < 3){
    return(data.frame())
  }
  
  enrichmet(sig_ids, pathways_df)$pathway_enrichment_results
}


## 2.5 MSEA (Functional scoring basado en ranking)
run_MSEA <- function(all_res, pathways_df){
  
  kegg_ids <- sapply(all_res$metabolite, function(x){
    tryCatch({
      res <- keggFind("compound", x)
      if(length(res) > 0){
        sub("cpd:", "", names(res)[1])
      } else NA
    }, error = function(e) NA)
  })
  
  ranked <- all_res$logFC
  names(ranked) <- kegg_ids
  
  valid <- !is.na(names(ranked))
  ranked <- ranked[valid]
  
  ranked <- sort(ranked, decreasing = TRUE)
  
  scores <- sapply(pathways_df$Metabolites, function(mets){
    
    mets <- unlist(strsplit(mets, ","))
    inter <- intersect(names(ranked), mets)
    
    if(length(inter) < 3) return(NA)
    
    mean(ranked[inter])
  })
  
  data.frame(
    Pathway = pathways_df$Pathway,
    Score = scores
  ) %>% na.omit() %>% arrange(desc(abs(Score)))
}


## 2.6 Topological (aproximación simple)
run_topological <- function(sig_ids, pathways_df){
  
  scores <- sapply(pathways_df$Metabolites, function(mets){
    mets <- unlist(strsplit(mets, ","))
    length(intersect(sig_ids, mets)) / max(length(mets), 1)
  })
  
  data.frame(
    Pathway = pathways_df$Pathway,
    TopoScore = scores
  ) %>% arrange(desc(TopoScore))
}


# Pipeline principal

run_pipeline <- function(se, mode_name){
  
  cat("\nProcesando:", mode_name, "\n")
  
  stats <- get_significant_metabolites(se)
  
  sig_ids <- map_to_kegg(stats$sig$metabolite)
  
  pathways_df <- get_pathways()
  
  list(
    ORA = run_ORA(sig_ids, pathways_df),
    MSEA = run_MSEA(stats$all, pathways_df),
    TOPO = run_topological(sig_ids, pathways_df)
  )
}


# Ejecución
results_pos <- run_pipeline(data_list[[1]], "Positive")

# Comparación entre métodos

## Solapamiento (Jaccard)

jaccard <- function(a, b){
  length(intersect(a,b)) / length(unique(c(a,b)))
}

compare_methods <- function(res){
  
  ora <- head(res$ORA$Pathway, 10)
  msea <- head(res$MSEA$Pathway, 10)
  topo <- head(res$TOPO$Pathway, 10)
  
  list(
    ORA_vs_MSEA = jaccard(ora, msea),
    ORA_vs_TOPO = jaccard(ora, topo),
    MSEA_vs_TOPO = jaccard(msea, topo)
  )
}

print(compare_methods(results_pos))


## Heatmap de rankings

# Preparar top pathways comunes
top_n <- 15

ora_df <- results_pos$ORA

# detectar columna p automáticamente
p_col <- grep("p", colnames(ora_df), ignore.case = TRUE, value = TRUE)[1]

# ordenar ORA solo si existe
if(!is.null(ora_df) && nrow(ora_df) > 0 && !is.na(p_col)){
  ora <- ora_df %>%
    arrange(.data[[p_col]]) %>%
    head(top_n)
} else {
  ora <- data.frame(Pathway = character(), dummy = numeric())
}

msea <- results_pos$MSEA %>% head(top_n)
topo <- results_pos$TOPO %>% head(top_n)

# unificar pathways
all_paths <- unique(c(ora$Pathway, msea$Pathway, topo$Pathway))

# construir tabla
df <- data.frame(
  Pathway = all_paths,
  ORA = if(nrow(ora) > 0) -log10(ora[[p_col]][match(all_paths, ora$Pathway)]) else 0,
  MSEA = msea$Score[match(all_paths, msea$Pathway)],
  TOPO = topo$TopoScore[match(all_paths, topo$Pathway)]
)

df[is.na(df)] <- 0

library(tidyr)

df_long <- pivot_longer(df, -Pathway, names_to = "Method", values_to = "Score")

ggplot(df_long, aes(x = Method, y = Pathway, fill = Score)) +
  geom_tile() +
  scale_fill_gradient() +
  theme_minimal() +
  labs(title = "Comparación entre métodos", x = "Método", y = "Pathway")


## Número de pathways detectados

counts <- data.frame(
  Method = c("ORA", "MSEA", "TOPO"),
  Count = c(
    nrow(results_pos$ORA),
    nrow(results_pos$MSEA),
    nrow(results_pos$TOPO)
  )
)

ggplot(counts, aes(x = Method, y = Count)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "Número de pathways detectados")
