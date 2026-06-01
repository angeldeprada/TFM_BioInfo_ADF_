# ============================================================
# TFM: Análisis transcriptómico de microglía y astrocitos en EA
# Autor: Angel
# Fecha: 2026
# Datos: Mathys et al. 2023, Cell
# ============================================================
setwd("C:/Users/angel/Dropbox/PC/Máster Bioinformática y Bioestadística_/2026_TFM_2")

#Primero cargo los paquetes y las librerías:
install.packages("tidyverse")
install.packages("ggrepel")
install.packages("BiocManager")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("enrichplot")
BiocManager::install("clusterProfiler")
BiocManager::install("ReactomePA")
BiocManager::install("clusterProfiler")
BiocManager::install("dorothea")
BiocManager::install("viper")
install.packages("enrichR")
install.packages("ggVennDiagram")
install.packages("eulerr")
library(enrichR)
library(dorothea)
library(viper)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ReactomePA)
library(ggVennDiagram)
library(eulerr)
library(dplyr)

# ── ANALYSIS A (Progresion de la enfermedad considerando la patología global)
ast_A_s2v1 <- read.csv("Data/Analysis_A/Ast/Ast_gpath_trio_second_vs_first.csv")
ast_A_s3v2 <- read.csv("Data/Analysis_A/Ast/Ast_gpath_trio_third_vs_second.csv")

mic_A_s2v1 <- read.csv("Data/Analysis_A/Mic/Mic_gpath_trio_second_vs_first.csv")
mic_A_s3v2 <- read.csv("Data/Analysis_A/Mic/Mic_gpath_trio_third_vs_second.csv")




# ── ANALYSIS B (Four group y hago 4 vs 1) ──────────────────────────────────────────────────────────────
ast_B <- read.csv("Data/Analysis_B/Ast/Ast_group_fourth_vs_first.csv")
mic_B <- read.csv("Data/Analysis_B/Mic/Mic_group_fourth_vs_first.csv")


# Función para filtrar DEGs
filter_DEGs <- function(df, padj_cutoff = 0.05, logfc_cutoff = 0.25) {
  df %>%
    filter(p_adj.glb < padj_cutoff, abs(logFC) > logfc_cutoff) %>%
    mutate(direction = ifelse(logFC > 0, "up", "down")) %>%
    arrange(p_adj.glb)
}

# Aplicar a todos los dataframes
ast_A_s2v1_DEGs <- filter_DEGs(ast_A_s2v1)
ast_A_s3v2_DEGs <- filter_DEGs(ast_A_s3v2)
mic_A_s2v1_DEGs <- filter_DEGs(mic_A_s2v1)
mic_A_s3v2_DEGs <- filter_DEGs(mic_A_s3v2)
ast_B_DEGs       <- filter_DEGs(ast_B)
mic_B_DEGs       <- filter_DEGs(mic_B)


# Guardar DEGs filtrados
write.csv(ast_A_s2v1_DEGs, "Results/ast_A_s2v1_DEGs.csv", row.names = FALSE)
write.csv(ast_A_s3v2_DEGs, "Results/ast_A_s3v2_DEGs.csv", row.names = FALSE)
write.csv(mic_A_s2v1_DEGs, "Results/mic_A_s2v1_DEGs.csv", row.names = FALSE)
write.csv(mic_A_s3v2_DEGs, "Results/mic_A_s3v2_DEGs.csv", row.names = FALSE)
write.csv(ast_B_DEGs,      "Results/ast_B_DEGs.csv",      row.names = FALSE)
write.csv(mic_B_DEGs,      "Results/mic_B_DEGs.csv",      row.names = FALSE)

# Función para contar DEGs up/down
count_DEGs <- function(df_degs, label) {
  data.frame(
    comparison = label,
    up   = sum(df_degs$direction == "up"),
    down = sum(df_degs$direction == "down")
  )
}
#Obtener tabla con número de DEGs (up o downregulados) en cada tipo celular 

counts <- bind_rows(
  count_DEGs(ast_A_s2v1_DEGs, "Ast S2v1"),
  count_DEGs(ast_A_s3v2_DEGs, "Ast S3v2"),
  count_DEGs(mic_A_s2v1_DEGs, "Mic S2v1"),
  count_DEGs(mic_A_s3v2_DEGs, "Mic S3v2"),
  count_DEGs(ast_B_DEGs,      "Ast B"),
  count_DEGs(mic_B_DEGs,      "Mic B")
)
# Pasar a formato largo para poder hacer el gráfico
counts_long <- counts %>%
  pivot_longer(cols = c(up, down), names_to = "direction", values_to = "n") %>%
  mutate(
    comparison = factor(comparison, levels = c("Ast S2v1", "Ast S3v2", "Ast B",
                                               "Mic S2v1", "Mic S3v2", "Mic B")),
    direction  = factor(direction, levels = c("up", "down"))
  )
#Gráfico de barras mostrando el número de genes up y downregulados separando por tipo celular y estadios
ggplot(counts_long, aes(x = comparison, y = n, fill = direction)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("up" = "#E64B35", "down" = "#4DBBD5")) +
  labs(x = NULL, y = "Número de GDEs", fill = NULL) +
  theme_classic() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y  = element_text(size = 11),
    legend.position = "top"
  )
#Guardar el gráfico
ggsave(filename = "genes_counts_cell_types.tiff",  # archivo TIFF
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)



#Función para hacer el análisis GO, centrándome en la ontología "Biological Process"

run_GO_direction <- function(degs_df, direction_filter) {
  genes <- degs_df %>% 
    filter(direction == direction_filter) %>% 
    pull(gene)
  entrez <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  enrichGO(
    gene          = entrez$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

go_ast_s2v1_up   <- run_GO_direction(ast_A_s2v1_DEGs, "up")
go_ast_s2v1_down <- run_GO_direction(ast_A_s2v1_DEGs, "down")
go_ast_s3v2_up   <- run_GO_direction(ast_A_s3v2_DEGs, "up")
go_ast_s3v2_down <- run_GO_direction(ast_A_s3v2_DEGs, "down")
go_mic_s2v1_up   <- run_GO_direction(mic_A_s2v1_DEGs, "up")
go_mic_s2v1_down <- run_GO_direction(mic_A_s2v1_DEGs, "down")
go_mic_s3v2_up   <- run_GO_direction(mic_A_s3v2_DEGs, "up")
go_mic_s3v2_down <- run_GO_direction(mic_A_s3v2_DEGs, "down")
go_ast_B_up      <- run_GO_direction(ast_B_DEGs, "up")
go_ast_B_down    <- run_GO_direction(ast_B_DEGs, "down")
go_mic_B_up      <- run_GO_direction(mic_B_DEGs, "up")
go_mic_B_down    <- run_GO_direction(mic_B_DEGs, "down")

#Agrupo todos los resultados
go_list <- list(
  go_ast_s2v1_up   = go_ast_s2v1_up,
  go_ast_s2v1_down = go_ast_s2v1_down,
  go_ast_s3v2_up   = go_ast_s3v2_up,
  go_ast_s3v2_down = go_ast_s3v2_down,
  go_mic_s2v1_up   = go_mic_s2v1_up,
  go_mic_s2v1_down = go_mic_s2v1_down,
  go_mic_s3v2_up   = go_mic_s3v2_up,
  go_mic_s3v2_down = go_mic_s3v2_down,
  go_ast_B_up      = go_ast_B_up,
  go_ast_B_down    = go_ast_B_down,
  go_mic_B_up      = go_mic_B_up,
  go_mic_B_down    = go_mic_B_down
)

# Guardar todos los como CSV de una vez, pero en archivos independientes
lapply(names(go_list), function(name) {
  write.csv(as.data.frame(go_list[[name]]), 
            file = paste0(name, ".csv"), 
            row.names = FALSE)
})

#Función para hacer el análisis GO, centrándome en la ontología "Molecular Function"
run_GO_MF_direction<- function(degs_df, direction_filter) {
  genes <- degs_df %>% 
    filter(direction == direction_filter) %>% 
    pull(gene)
  entrez <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  enrichGO(
    gene          = entrez$ENTREZID,
    OrgDb         = org.Hs.eg.db,
    ont           = "MF",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

go_ast_MF_s2v1_up   <- run_GO_MF_direction(ast_A_s2v1_DEGs, "up")
go_ast_MF_s2v1_down <- run_GO_MF_direction(ast_A_s2v1_DEGs, "down")
go_ast_MF_s3v2_up   <- run_GO_MF_direction(ast_A_s3v2_DEGs, "up")
go_ast_MF_s3v2_down <- run_GO_MF_direction(ast_A_s3v2_DEGs, "down")
go_mic_MF_s2v1_up   <- run_GO_MF_direction(mic_A_s2v1_DEGs, "up")
go_mic_MF_s2v1_down <- run_GO_MF_direction(mic_A_s2v1_DEGs, "down")
go_mic_MF_s3v2_up   <- run_GO_MF_direction(mic_A_s3v2_DEGs, "up")
go_mic_MF_s3v2_down <- run_GO_MF_direction(mic_A_s3v2_DEGs, "down")
go_ast_MF_B_up      <- run_GO_MF_direction(ast_B_DEGs, "up")
go_ast_MF_B_down    <- run_GO_MF_direction(ast_B_DEGs, "down")
go_mic_MF_B_up      <- run_GO_MF_direction(mic_B_DEGs, "up")
go_mic_MF_B_down    <- run_GO_MF_direction(mic_B_DEGs, "down")

#Agrupo todos los resultados
go_list_MF <- list(
  go_ast_MF_s2v1_up   = go_ast_MF_s2v1_up,
  go_ast_MF_s2v1_down = go_ast_MF_s2v1_down,
  go_ast_MF_s3v2_up   = go_ast_MF_s3v2_up,
  go_ast_MF_s3v2_down = go_ast_MF_s3v2_down,
  go_mic_MF_s2v1_up   = go_mic_MF_s2v1_up,
  go_mic_MF_s2v1_down = go_mic_MF_s2v1_down,
  go_mic_MF_s3v2_up   = go_mic_MF_s3v2_up,
  go_mic_MF_s3v2_down = go_mic_MF_s3v2_down,
  go_ast_MF_B_up      = go_ast_MF_B_up,
  go_ast_MF_B_down    = go_ast_MF_B_down,
  go_mic_MF_B_up      = go_mic_MF_B_up,
  go_mic_MF_B_down    = go_mic_MF_B_down
)

# Guardar todos los como CSV de una vez, pero en archivos independientes
lapply(names(go_list_MF), function(name) {
  write.csv(as.data.frame(go_list_MF[[name]]), 
            file = paste0(name, ".csv"), 
            row.names = FALSE)
})
#Aquí utilizo los archivos csv generados y selecciono las vías que considero más relevantes biológicamente para realizar el gráfico dotplot. 
#Realizo una gráfica por comparación. 
#Dotplots: 

GO_2v1_ast  <- read.csv("Ast_2vs1_GO.csv", sep = ";")

ggplot(GO_2v1_ast , aes(x = Changes, 
                        y = factor(Description, levels = sort(unique(Description), decreasing = TRUE)),
                        color = -log10(p.adjust),
                        size = Count)) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1.5, 10),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "", color = "-log10(p.adjust)", size = "Nº genes") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))

ggsave("Results/dotplot_ast_2vs1.tiff", width = 10, height = 8, dpi = 300)


GO_3v2_ast  <- read.csv("Ast_3vs2_GO.csv", sep = ";")

ggplot(GO_3v2_ast , aes(x = Changes, 
                        y = factor(Description, levels = sort(unique(Description), decreasing = TRUE)),
                        color = -log10(p.adjust),
                        size = Count)) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1.5, 10),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "", color = "-log10(p.adjust)", size = "Nº genes") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))

ggsave("Results/dotplot_ast_3vs2.tiff", width = 10, height = 8, dpi = 300)


GO_2v1_mic  <- read.csv("Mic_2vs1_GO.csv", sep = ";")

ggplot(GO_2v1_mic , aes(x = Changes, 
                        y = factor(Description, levels = sort(unique(Description), decreasing = TRUE)),
                        color = -log10(p.adjust),
                        size = Count)) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1.5, 10),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "", color = "-log10(p.adjust)", size = "Nº genes") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))

ggsave("Results/dotplot_mic_2vs1.tiff", width = 10, height = 8, dpi = 300)


GO_3v2_mic  <- read.csv("Mic_3vs2_GO.csv", sep = ";")

ggplot(GO_3v2_mic , aes(x = Changes, 
                        y = factor(Description, levels = sort(unique(Description), decreasing = TRUE)),
                        color = -log10(p.adjust),
                        size = Count)) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1.5, 10),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "", color = "-log10(p.adjust)", size = "Nº genes") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))

ggsave("Results/dotplot_mic_3vs2.tiff", width = 10, height = 8, dpi = 300)





#Volcano plots 

# Función para volcano plot
volcano_plot <- function(df_full, df_degs, titulo, 
                         padj_cutoff = 0.05, logfc_cutoff = 0.25,
                         genes_to_label = NULL) {  # <-- nuevo parámetro
  
  df_full <- df_full %>%
    mutate(
      sig = case_when(
        p_adj.glb < padj_cutoff & logFC > logfc_cutoff  ~ "up",
        p_adj.glb < padj_cutoff & logFC < -logfc_cutoff ~ "down",
        TRUE ~ "ns"
      ),
      neg_log10_p = -log10(p_adj.glb)
    )
  
  # Indico que los genes a resaltar son la lista que indicaré para cada comparación. En caso de no dar una lista de genes, se resaltarán los más significativos.
  if (!is.null(genes_to_label)) {
    top_genes <- df_full %>% filter(gene %in% genes_to_label)
  } else {
    top_genes <- df_degs %>% arrange(p_adj.glb) %>% head(10)
  }
  
  ggplot(df_full, aes(x = logFC, y = neg_log10_p, color = sig)) +
    geom_point(alpha = 0.5, size = 1.5) +
    scale_color_manual(values = c("up" = "#E64B35", "down" = "#4DBBD5", "ns" = "grey70")) +
    geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "black") +
    ggrepel::geom_text_repel(
      data = top_genes %>% mutate(neg_log10_p = -log10(p_adj.glb)),
      aes(label = gene), color = "black", size = 6, max.overlaps = 15
    ) +
    labs(title = titulo, x = "log2 Fold Change", y = "-log10 padj", color = "") +
    theme_bw() +
    theme(axis.title = element_text(size = 18, face = "bold"),
          axis.text  = element_text(size = 16))
}

mis_genes_ast_2vs1=c("ROBO2", "SHANK3", "GRM5", "KCNQ5", "RPL29", "RPL35", "RPS15")
p <- volcano_plot(ast_A_s2v1, ast_A_s2v1_DEGs, "Astrocitos — Early",
                  genes_to_label = mis_genes_ast_2vs1)
p
ggsave(filename = "volcano_astrocitos_early.tiff",  # archivo TIFF
       plot = p,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)
p

mis_genes_ast_3vs2<-c("LAMB2", "SPARC","MT1E", "MT1F","SCL32A8","NTN5", "ANKRD31", "TMTC2")
q=volcano_plot(ast_A_s3v2, ast_A_s3v2_DEGs, "Astrocitos — Late",
               genes_to_label=mis_genes_ast_3vs2)
q
ggsave(filename = "volcano_astrocitos_late.tiff",  # archivo TIFF
       plot = q,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)


mis_genes_MIC_2vs1=c("COX7C","COX6C", "UCHL1", "RPL41", "RPLP2", "PTPRG", "LPL", "HDAC9")

r=volcano_plot(mic_A_s2v1, mic_A_s2v1_DEGs, "Microglía — Early",
               genes_to_label = mis_genes_MIC_2vs1)
r
ggsave(filename = "volcano_microglia_early.tiff",  # archivo TIFF
       plot = r,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)
mis_genes_MIC_3vs2=c("ITGAL", "PLVAP", "HPN", "FGL1", "IRF1", "CXCR4", "APOE", "NAPMT", "HIF1A", "CRLF1")

s=volcano_plot(mic_A_s3v2, mic_A_s3v2_DEGs, "Microglía — Late",
               genes_to_label = mis_genes_MIC_3vs2)
ggsave(filename = "volcano_microglia_late.tiff",  # archivo TIFF
       plot = s,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)
volcano_plot(ast_B, ast_B_DEGs, "Astrocitos — Grupo 4 vs 1")
volcano_plot(mic_B, mic_B_DEGs, "Microglía — Grupo 4 vs 1")


#Solapamiento de DEGS entre condiciones. Ver cuantos genes se comparte entre condiciones

# Solapamiento Astrocitos
ast_overlap_up <- intersect(
  ast_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene),
  ast_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene)
)
ast_overlap_down <- intersect(
  ast_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene),
  ast_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene)
)

# Solapamiento Microglía
mic_overlap_up <- intersect(
  mic_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene),
  mic_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene)
)

mic_overlap_down <- intersect(
  mic_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene),
  mic_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene)
)


# Solapamiento Astrocitos vs Microglía — Early
early_shared_up   <- intersect(
  ast_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene),
  mic_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene)
)
early_shared_down <- intersect(
  ast_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene),
  mic_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene)
)
# Solapamiento Astrocitos vs Microglía — Late
late_shared_up   <- intersect(
  ast_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene),
  mic_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene)
)
late_shared_down <- intersect(
  ast_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene),
  mic_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene)
)




#Diagramas de Venn
# Función para hacer euler plots proporcionales
euler_plot <- function(list1, list2, name1, name2, titulo) {
  n1 <- length(list1)
  n2 <- length(list2)
  n12 <- length(intersect(list1, list2))
  
  fit <- euler(c(A = n1 - n12, B = n2 - n12, "A&B" = n12))
  names(fit$original.values) <- c(name1, name2, paste(name1, name2, sep = "&"))
  
  plot(fit, 
       quantities = TRUE,
       labels = list(font = 2),
       fills = list(fill = c("#E64B35", "#4DBBD5"), alpha = 0.5),
       main = titulo)
}
# Astrocitos
euler_plot(ast_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene),
           ast_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene),
           "Early", "Late", "Astrocitos UP")

euler_plot(ast_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene),
           ast_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene),
           "Early", "Late", "Astrocitos DOWN")

# Microglía
euler_plot(mic_A_s2v1_DEGs %>% filter(direction == "up") %>% pull(gene),
           mic_A_s3v2_DEGs %>% filter(direction == "up") %>% pull(gene),
           "Early", "Late", "Microglía UP")

euler_plot(mic_A_s2v1_DEGs %>% filter(direction == "down") %>% pull(gene),
           mic_A_s3v2_DEGs %>% filter(direction == "down") %>% pull(gene),
           "Early", "Late", "Microglía DOWN")





#Cargo los datos de GWAS GCST90027158 paper Bellenguez 2022 Nature Genetics
gwas_raw <- read.delim("Data/GCST90027158_associations_export.tsv", header = TRUE)
gwas_genes_info <- gwas_raw %>%
  separate_rows(mappedGenes, sep = ",") %>%
  mutate(mappedGenes = trimws(mappedGenes)) %>%
  filter(mappedGenes != "-", mappedGenes != "") %>%
  group_by(mappedGenes) %>%
  slice_min(pValue, n = 1) %>%  # si un gen aparece varias veces, quedarse con el SNP más significativo
  ungroup() %>%
  dplyr::select(mappedGenes, pValue, orValue) %>%
  arrange(pValue)

# Función para calcular intersección DEGs con info de riesgo/protector
intersect_gwas <- function(degs_df, cell_type, comparison) {
  degs_df %>%
    filter(gene %in% gwas_genes_info$mappedGenes) %>%
    left_join(gwas_genes_info, by = c("gene" = "mappedGenes")) %>%
    dplyr::select(gene, logCPM, logFC, direction, pValue, orValue) %>%
    mutate(cell_type = cell_type, comparison = comparison)
}


# Aplicar a todas las comparaciones
ast_s2v1_gwas <- intersect_gwas(ast_A_s2v1_DEGs, "Astrocitos", "Early")
ast_s3v2_gwas <- intersect_gwas(ast_A_s3v2_DEGs, "Astrocitos", "Late")
mic_s2v1_gwas <- intersect_gwas(mic_A_s2v1_DEGs, "Microglía", "Early")
mic_s3v2_gwas <- intersect_gwas(mic_A_s3v2_DEGs, "Microglía", "Late")
ast_B_gwas    <- intersect_gwas(ast_B_DEGs,       "Astrocitos", "4vs1")
mic_B_gwas    <- intersect_gwas(mic_B_DEGs,       "Microglía",  "4vs1")

# Juntar Analysis A (Early y Late para Ast y Mic)
all_gwas_degs <- bind_rows(
  ast_s2v1_gwas,
  ast_s3v2_gwas,
  mic_s2v1_gwas,
  mic_s3v2_gwas,
  ast_B_gwas,
  mic_B_gwas
) %>%
  mutate(
    comparison = factor(comparison, levels = c("Early", "Late", "4vs1"))
  )
#Identificar cada uno de los genes como "de riesgo o protector"
all_gwas_degs <- all_gwas_degs %>%
  mutate(efecto = ifelse(orValue > 1, "Riesgo", "Protector"))

# Ver cuántos genes hay de cada tipo
all_gwas_degs %>% distinct(gene, efecto) %>% count(efecto)



ggplot(all_gwas_degs, aes(x = comparison,
                          y = factor(gene, levels = sort(unique(gene), decreasing = TRUE)),
                          color = logFC,
                          size = -log10(pValue))) +
  geom_point(alpha = 0.8) +
  scale_color_gradient(low = "#4DBBD5", high = "#E64B35") +
  scale_size_continuous(range = c(2, 10)) +
  facet_grid(efecto ~ cell_type, scales = "free_y") +
  labs(x = "Comparación", y = "Gen",
       color = "logFC (DGEA)", size = "-log10(pValue GWAS)") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8),
        strip.text = element_text(face = "bold"))

ggsave("gwas_degs_bubble_plot.tiff", width = 10, height = 8, dpi = 300)




#Identificación de factores de transcripción reguladores: 

# Bases de datos de TFs
dbs_TF <- c("ChEA_2022", "TRRUST_Transcription_Factors_2019")

# Función para correr EnrichR
run_enrichR_TF <- function(degs_df, direction_filter, cell_type, comparison) {
  genes <- degs_df %>%
    filter(direction == direction_filter) %>%
    pull(gene)
  
  result <- enrichr(genes, dbs_TF)
  
  bind_rows(
    result[["ChEA_2022"]] %>% mutate(db = "ChEA_2022"),
    result[["TRRUST_Transcription_Factors_2019"]] %>% mutate(db = "TRRUST")
  ) %>%
    filter(Adjusted.P.value < 0.05) %>%
    mutate(cell_type = cell_type, 
           comparison = comparison, 
           direction = direction_filter) %>%
    arrange(Adjusted.P.value)
}

# Correr para todas las comparaciones
tf_ast_s2v1_up   <- run_enrichR_TF(ast_A_s2v1_DEGs, "up",   "Astrocitos", "Early")
tf_ast_s2v1_down <- run_enrichR_TF(ast_A_s2v1_DEGs, "down", "Astrocitos", "Early")
tf_ast_s3v2_up   <- run_enrichR_TF(ast_A_s3v2_DEGs, "up",   "Astrocitos", "Late")
tf_ast_s3v2_down <- run_enrichR_TF(ast_A_s3v2_DEGs, "down", "Astrocitos", "Late")
tf_mic_s2v1_up   <- run_enrichR_TF(mic_A_s2v1_DEGs, "up",   "Microglía",  "Early")
tf_mic_s2v1_down <- run_enrichR_TF(mic_A_s2v1_DEGs, "down", "Microglía",  "Early")
tf_mic_s3v2_up   <- run_enrichR_TF(mic_A_s3v2_DEGs, "up",   "Microglía",  "Late")
tf_mic_s3v2_down <- run_enrichR_TF(mic_A_s3v2_DEGs, "down", "Microglía",  "Late")


all_TF <- bind_rows(
  tf_ast_s2v1_up,
  tf_ast_s2v1_down,
  tf_ast_s3v2_up,
  tf_mic_s2v1_up,
  tf_mic_s3v2_up
) %>%
  mutate(
    # Extraer solo el nombre del TF limpio
    TF_name = gsub(" .*", "", Term),
    comparison = factor(comparison, levels = c("Early", "Late")),
    direction = factor(direction, levels = c("up", "down"))
  )




# TFs únicos por población y estadio
all_TF %>%
  group_by(cell_type, comparison, direction) %>%
  summarise(
    n_TFs = n_distinct(TF_name),
    TFs = paste(unique(TF_name), collapse = ", ")
  ) %>%
  arrange(cell_type, comparison, direction)


tf_counts_all <- all_TF %>%
  group_by(cell_type, comparison, direction) %>%
  summarise(n_TFs = n_distinct(TF_name), .groups = "drop") %>%
  complete(cell_type, comparison, direction, fill = list(n_TFs = 0)) %>%
  mutate(
    grupo = paste(cell_type, comparison, direction),
    grupo = factor(grupo, levels = c(
      "Astrocitos Early up", "Astrocitos Early down",
      "Astrocitos Late up", "Astrocitos Late down",
      "Microglía Early up", "Microglía Early down",
      "Microglía Late up", "Microglía Late down"
    ))
  )


tf_1 <- ggplot(tf_counts_all, aes(x = grupo, y = n_TFs, fill = direction)) +
  geom_col(colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("up" = "#E64B35", "down" = "#4DBBD5")) +
  labs(x = "", y = "Nº TFs únicos", fill = "") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    legend.position = "top",
    panel.grid = element_blank()
  )
tf_1
ggsave(filename = "TFs_counts_cell_types.tiff",  # archivo TIFF
       plot = tf_1,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)




tf_relevantes <- all_TF %>%
  filter(
    (cell_type == "Astrocitos" & comparison == "Early" & direction == "up") |
      (cell_type == "Microglía"  & comparison == "Early" & direction == "up") |
      (cell_type == "Microglía"  & comparison == "Late"  & direction == "up")
  ) %>%
  group_by(cell_type, comparison, direction) %>%
  slice_min(Adjusted.P.value, n = 5) %>%
  pull(TF_name) %>%
  unique()

cat("TFs seleccionados:", length(tf_relevantes), "\n")
print(tf_relevantes)
all_TF_filtered <- all_TF %>%
  filter(TF_name %in% tf_relevantes) %>%
  group_by(TF_name, cell_type, comparison, direction) %>%
  slice_min(Adjusted.P.value, n = 1) %>%
  ungroup()
# Dotplot
# Astrocitos
TF_ast <-ggplot(all_TF_filtered %>% filter(cell_type == "Astrocitos"),
                aes(x = interaction(direction, comparison),
                    y = factor(TF_name, levels = sort(unique(TF_name), decreasing = TRUE)),
                    color = -log10(Adjusted.P.value),
                    size = as.numeric(sub("/.*", "", Overlap)))) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1, 5),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "Factor de transcripción",
       color = "-log10(p.adjust)", size = "Nº genes",
       title = "Astrocitos") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))
TF_ast
ggsave(filename = "TF_ast.tiff",  # archivo TIFF
       plot = TF_ast,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
       
)

# Microglía
TF_mic <-ggplot(all_TF_filtered %>% filter(cell_type == "Microglía"),
                aes(x = interaction(direction, comparison),
                    y = factor(TF_name, levels = sort(unique(TF_name), decreasing = TRUE)),
                    color = -log10(Adjusted.P.value),
                    size = as.numeric(sub("/.*", "", Overlap)))) +
  geom_point(alpha = 0.8) +
  scale_color_gradientn(colors = c("#006600", "#000066", "#520066"),
                        limits = c(1, 5),
                        oob = scales::squish) +
  scale_size_continuous(range = c(3, 10)) +
  labs(x = "", y = "Factor de transcripción",
       color = "-log10(p.adjust)", size = "Nº genes",
       title = "Microglía") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))
TF_mic
ggsave(filename = "TF_mic.tiff",  # archivo TIFF
       plot = TF_mic,
       width = 8,    # ancho en pulgadas
       height = 6,   # alto en pulgadas
       dpi = 300,    # resolución
)