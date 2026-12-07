# ==========================================================================
# Módulo 07. Expresión diferencial (DESeq2)
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "RNA-seq" (avanzado) — Módulo 07
#
# Descripción: En el Módulo 06 cuantificamos los transcritos de
#   Chlorella vulgaris con Salmon y Kallisto y guardamos la matriz de
#   conteos de la corrida de demostración. En este módulo se responde
#   la pregunta central de un experimento de RNA-seq: ¿qué genes
#   cambian su expresión entre dos condiciones? Se usa DESeq2, el
#   paquete de Bioconductor para la expresión diferencial, en dos
#   partes. En la Parte A se analiza el conjunto airway, el ejemplo
#   clásico de DESeq2: células musculares lisas de vía aérea tratadas
#   con dexametasona frente a control, con 4 réplicas biológicas por
#   condición. En la Parte B se analiza el proyecto de la serie: las
#   6 corridas de Chlorella vulgaris del estudio PRJNA378177 (WT, EMS
#   y UV, 2 réplicas por condición), cuantificadas con Salmon a partir
#   de submuestras de 100,000 pares de lecturas por corrida, con la
#   misma semilla (20261113) y el mismo método de los Módulos 05 y 06.
#
#   DESeq2 modela los conteos de cada gen con una distribución
#   binomial negativa: estima un factor de tamaño por muestra (para
#   que librerías de distinto tamaño sean comparables), estima la
#   dispersión de cada gen (cuánto varía su conteo entre réplicas
#   más allá de lo que explica el azar de muestreo) y prueba, gen por
#   gen, si el cambio entre condiciones es distinto de cero con la
#   prueba de Wald. El resultado es una tabla con, para cada gen, el
#   cambio en escala log2 (log2FoldChange), su valor p y su valor p
#   ajustado por pruebas múltiples (padj, método de Benjamini y
#   Hochberg). Un gen se considera diferencialmente expresado cuando
#   su padj es menor que 0.05 y su cambio absoluto supera el doble
#   (|log2FC| mayor que 1).
#
# Objetivos de aprendizaje:
#   - Explicar qué es la expresión diferencial y por qué los conteos
#     crudos no se comparan directamente entre muestras.
#   - Explicar qué es el factor de tamaño de DESeq2 y cómo normaliza
#     las librerías.
#   - Explicar qué es la dispersión en el modelo binomial negativo y
#     por qué se estima por gen y se suaviza con la tendencia.
#   - Construir un DESeqDataSet a partir de una matriz de conteos y
#     una tabla de diseño, y correr el análisis completo con DESeq().
#   - Interpretar la tabla de resultados: baseMean, log2FoldChange,
#     lfcSE, stat, pvalue y padj.
#   - Aplicar lfcShrink para contraer los cambios de los genes con
#     pocos conteos hacia valores más estables.
#   - Leer e interpretar un gráfico MA, un volcán, un PCA, un mapa de
#     calor de distancias entre muestras y un mapa de calor de los
#     genes más diferenciales.
#   - Comparar dos tratamientos (EMS y UV) contra el mismo control
#     (WT) en Chlorella vulgaris y describir qué cambia en cada caso.
#
# Requisitos: R con los paquetes tidyverse, DESeq2 y airway
#   (Bioconductor). Instálalos con:
#     install.packages("tidyverse")
#     if (!requireNamespace("BiocManager", quietly = TRUE)) {
#       install.packages("BiocManager")
#     }
#     BiocManager::install(c("DESeq2", "airway"))
#   El paquete airway trae el conjunto de datos de la Parte A; no
#   necesita descarga aparte. Para la Parte B hace falta además el
#   paquete tximport solo si se quiere reconstruir la matriz de
#   conteos desde los archivos quant.sf de Salmon:
#     BiocManager::install("tximport")
#
# Datos de entrada (deben estar junto a este script):
#   - 07_matriz_conteos_chlorella.csv: conteos estimados por
#     transcrito (Salmon) para las 6 corridas de PRJNA378177. Se
#     construye con el guion 07_cuantificar_6_muestras.sh (limpieza
#     + submuestra de 100,000 pares con semilla 20261113 + Salmon,
#     con los mismos parámetros de los Módulos 04, 05 y 06) y con el
#     script 07_construir_matriz_conteos.R (tximport, a nivel de
#     transcrito). La corrida SRR5314137 (WT_rep2) se reutiliza de la
#     cuantificación del Módulo 06, con sus lecturas limpias con
#     fastp; las otras 5 corridas se limpian con cutadapt (misma
#     receta: adaptadores TruSeq, calidad 20, longitud mínima 36 nt)
#     porque en el equipo donde se preparó este módulo fastp no
#     arranca (le falta la librería libisal.so.2). El guion usa
#     fastp cuando está disponible y cutadapt solo si fastp no
#     arranca.
#     El archivo CSV publicado en el repositorio ya contiene la
#     matriz completa, así que el módulo corre sin cuantificar nada.
#   - 02_muestras_chlorella_sra.csv: tabla de diseño de las 6
#     corridas (muestra, condición, réplica, corrida SRA), del
#     Módulo 02.
#   - 07_matriz_tpm_chlorella.csv: TPM por transcrito para las 6
#     corridas (solo como referencia; DESeq2 usa conteos, no TPM).
#
# Archivos que produce este módulo:
#   - 07_resultados_airway.csv        resultados DESeq2 (dex vs control)
#   - 07_resultados_chlorella_uv.csv  resultados DESeq2 (UV vs WT)
#   - 07_resultados_chlorella_ems.csv resultados DESeq2 (EMS vs WT)
#   - 07_resumen_expresion_diferencial.csv  conteos de genes DE por contraste
#   - 07_dispersion_airway.png, 07_ma_airway.png,
#     07_volcano_airway.png, 07_pca_airway.png,
#     07_distancia_airway.png, 07_heatmap_top_airway.png,
#     07_pca_chlorella.png, 07_volcano_chlorella_uv.png,
#     07_volcano_chlorella_ems.png, 07_ma_chlorella_uv.png,
#     07_genes_de_chlorella.png, 07_heatmap_top_chlorella.png
#
# Organismo de trabajo: Chlorella vulgaris (microalga verde, TaxID 3077).
# Estudio del proyecto: PRJNA378177 (ver Módulo 02).
# ==========================================================================

# --------------------------------------------------------------------------
# 0. Preparación
# --------------------------------------------------------------------------
suppressWarnings(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))

library(tidyverse)
library(DESeq2)
library(airway)

# Paleta Evangelion Unidad 01 (guía de estilo de la serie, 2026-12-01).
col_control  <- "#90EE90"  # control / WT
col_principal <- "#8E7CC3" # serie principal / tratamiento azul
col_acento   <- "#FF1493"  # acento / tratamiento rojo / umbrales
col_violeta  <- "#5E4396"  # líneas oscuras / texto estadístico
col_lavanda  <- "#C5B4E3"  # bandas suaves
col_gris     <- "#BDBDBD"  # neutro / no significativo
col_tinta    <- "#1A1A1A"  # tinta, contornos, ejes
col_texto2   <- "#4A4A4A"  # texto secundario
grad_calor   <- c("#F7F5FC", "#D8CEEE", "#8E7CC3", "#D81B7A", "#880E4F")

# Tema unificado de la serie para todos los gráficos.
tema_publicacion <- theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", colour = col_tinta,
                              hjust = 0.5),
    plot.subtitle = element_text(colour = col_texto2, hjust = 0.5),
    plot.title.position = "plot",
    panel.border = element_rect(colour = col_tinta, linewidth = 0.9,
                                fill = NA),
    panel.grid.major = element_line(colour = "gray84",
                                    linetype = "dotted", linewidth = 0.45),
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold", colour = col_tinta),
    axis.ticks = element_line(colour = col_tinta),
    legend.position = "top",
    legend.title = element_text(face = "bold", colour = col_tinta),
    plot.margin = margin(14, 18, 12, 14),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )

# Umbrales de expresión diferencial usados en todo el módulo.
umbral_padj <- 0.05
umbral_log2fc <- 1

# --------------------------------------------------------------------------
# 1. Qué es la expresión diferencial
# --------------------------------------------------------------------------
# Un experimento de RNA-seq compara dos condiciones (aquí: tratadas
# frente a control) y pregunta, para cada gen, si su expresión cambia
# entre ellas. La matriz de conteos tiene una fila por gen y una
# columna por muestra; cada celda es el número de lecturas asignadas
# a ese gen en esa muestra. Esos conteos no se comparan tal cual,
# por tres razones:
#   1. Tamaño de librería: una muestra con más lecturas totales tiene
#      conteos mayores en casi todos los genes, sin que nada haya
#      cambiado biológicamente.
#   2. Composición: si unos pocos genes acaparan gran parte de las
#      lecturas en una muestra, los demás genes quedan con menos
#      lecturas aunque su expresión real no haya bajado.
#   3. Variabilidad biológica: dos réplicas de la misma condición no
#      dan el mismo conteo; esa variación entre réplicas es la que
#      decide si un cambio observado es real o es ruido.
# DESeq2 resuelve los tres puntos con un modelo por gen. Primero
# calcula un factor de tamaño por muestra con el método de la
# mediana de razones: para cada gen divide su conteo por la media
# geométrica de ese gen en todas las muestras y toma la mediana de
# esos cocientes en la muestra; dividir los conteos por ese factor
# deja las muestras en la misma escala. Después modela cada conteo
# con una distribución binomial negativa, que tiene dos parámetros:
# la media y la dispersión. La dispersión mide cuánto varía el gen
# entre réplicas más allá del azar de muestreo; se estima por gen y
# luego se suaviza hacia una tendencia que depende de la media, para
# que los genes con pocos conteos (cuya dispersión se estima mal)
# tomen prestada información de los demás genes. Con la media y la
# dispersión ajustadas, DESeq2 estima el cambio entre condiciones
# en escala log2 (log2FoldChange) y lo prueba con la prueba de Wald:
# el cambio estimado dividido por su error estándar sigue, bajo la
# hipótesis de que no hay cambio, una distribución normal estándar,
# de donde sale el valor p. Como se prueban miles de genes a la vez,
# el valor p se ajusta por pruebas múltiples con el método de
# Benjamini y Hochberg (padj): un padj de 0.05 significa que, entre
# los genes declarados diferenciales, se espera que el 5 % sean
# falsos positivos. Por último, lfcShrink contrae los cambios
# estimados de los genes con pocos conteos, que son los más
# inestables, hacia valores más conservadores.

# --------------------------------------------------------------------------
# 2. Parte A. El conjunto airway: dexametasona frente a control
# --------------------------------------------------------------------------
# airway es el conjunto de datos de ejemplo de Bioconductor para
# practicar DESeq2. Son células musculares lisas de vía aérea de
# cuatro líneas celulares distintas (N61311, N052611, N080611 y
# N061011), cada una con una muestra sin tratar (untrt) y una
# tratada con dexametasona (trt), un glucocorticoide. La
# dexametasona cambia la expresión de cientos de genes; el diseño
# incluye la línea celular como factor de bloqueo (design = ~cell +
# dex) porque cada línea responde con su propio nivel basal, y lo
# que interesa es el efecto del tratamiento dentro de cada línea.
data("airway")
cat("airway: ", nrow(airway), " genes x ", ncol(airway), " muestras\n",
    sep = "")
print(as.data.frame(colData(airway)[, c("cell", "dex")]))

conteos_airway <- assay(airway)
cat("Suma de conteos por muestra (tamaño de librería):\n")
print(colSums(conteos_airway))
cat("Genes con al menos un conteo: ",
    sum(rowSums(conteos_airway) > 0), " de ", nrow(airway), "\n", sep = "")

# --------------------------------------------------------------------------
# 2.1 El DESeqDataSet y el filtrado previo
# --------------------------------------------------------------------------
# El DESeqDataSet junta la matriz de conteos con la tabla de diseño
# (colData): cada columna de la matriz corresponde a una fila de
# colData, en el mismo orden, y design dice qué factores explican
# las diferencias entre muestras. Antes de correr el análisis se
# quitan los genes con muy pocos conteos en total: con 10 conteos
# repartidos entre 8 muestras no hay información suficiente para
# estimar nada, y quitarlos reduce el número de pruebas múltiples.
dds_airway <- DESeqDataSet(airway, design = ~ cell + dex)
dds_airway$dex <- relevel(dds_airway$dex, ref = "untrt")
conservar_airway <- rowSums(counts(dds_airway)) >= 10
cat("Genes tras el filtrado previo (>= 10 conteos en total): ",
    sum(conservar_airway), " de ", nrow(dds_airway), "\n", sep = "")
dds_airway <- dds_airway[conservar_airway, ]

# --------------------------------------------------------------------------
# 2.2 Correr DESeq2
# --------------------------------------------------------------------------
# DESeq() hace, en un solo llamado, los tres pasos del modelo:
# estima los factores de tamaño, estima las dispersiones (por gen y
# su tendencia) y ajusta el modelo binomial negativo con la prueba
# de Wald. Con 8 muestras y unos 30,000 genes tarda menos de un
# minuto en una computadora normal.
dds_airway <- DESeq(dds_airway)
cat("Factores de tamaño (airway):\n")
print(round(sizeFactors(dds_airway), 3))

# --------------------------------------------------------------------------
# 2.3 La tabla de resultados
# --------------------------------------------------------------------------
# results() extrae el contraste de interés: dex trt frente a untrt.
# Cada fila es un gen, con baseMean (media de conteos normalizados
# en todas las muestras), log2FoldChange (cambio estimado en escala
# log2: positivo significa más expresión con dexametasona),
# lfcSE (error estándar del cambio), stat (estadístico de Wald),
# pvalue y padj (valor p ajustado por Benjamini-Hochberg). Los
# genes con padj NA son genes cuyo conteo es tan bajo o tan
# extremo que DESeq2 no los prueba (filtrado independiente y
# valores atípicos de Cook).
res_airway <- results(dds_airway, contrast = c("dex", "trt", "untrt"))
res_airway <- res_airway[order(res_airway$padj), ]
cat("Genes con padj < 0.05 (airway, dex vs control): ",
    sum(res_airway$padj < umbral_padj, na.rm = TRUE), "\n", sep = "")

# lfcShrink contrae los cambios de los genes con pocos conteos. Con
# type = "normal" usa la aproximación normal y no necesita paquetes
# adicionales; el resultado es el mismo log2FoldChange, pero con los
# valores extremos de los genes poco expresados acercados hacia
# cero. A partir de aquí se usa el cambio contraído para los
# gráficos y para decidir qué genes son diferenciales.
res_airway_shr <- lfcShrink(dds_airway, coef = "dex_trt_vs_untrt",
                            type = "normal")
res_airway_shr <- res_airway_shr[order(res_airway_shr$padj), ]

# Genes diferenciales con los umbrales del módulo.
de_airway <- as_tibble(res_airway_shr, rownames = "gen") %>%
  filter(!is.na(padj)) %>%
  mutate(diferencial = padj < umbral_padj &
           abs(log2FoldChange) > umbral_log2fc,
         direccion = case_when(
           diferencial & log2FoldChange > 0 ~ "mayor con dexametasona",
           diferencial & log2FoldChange < 0 ~ "menor con dexametasona",
           TRUE ~ "sin cambio"))
n_de_airway <- sum(de_airway$diferencial)
n_up_airway <- sum(de_airway$direccion == "mayor con dexametasona")
n_down_airway <- sum(de_airway$direccion == "menor con dexametasona")
cat("Genes diferenciales (airway, padj < 0.05 y |log2FC| > 1): ",
    n_de_airway, " (", n_up_airway, " mayor y ", n_down_airway,
    " menor con dexametasona)\n", sep = "")
cat("Gen con el mayor aumento: ",
    de_airway$gen[which.max(de_airway$log2FoldChange)], ", log2FC = ",
    sprintf("%.2f", max(de_airway$log2FoldChange, na.rm = TRUE)), "\n",
    sep = "")
cat("Gen con la mayor disminución: ",
    de_airway$gen[which.min(de_airway$log2FoldChange)], ", log2FC = ",
    sprintf("%.2f", min(de_airway$log2FoldChange, na.rm = TRUE)), "\n",
    sep = "")

write_csv(as_tibble(res_airway_shr, rownames = "gen"),
          "07_resultados_airway.csv")

# --------------------------------------------------------------------------
# 2.4 Gráficos de la Parte A (airway)
# --------------------------------------------------------------------------
# Todos los gráficos se exportan al final de esta sección con
# ggsave() activo, en PNG a 300 dpi.

# --- Gráfico 1: dispersión frente a media -------------------------------
# La dispersión es el parámetro que mide la variación entre
# réplicas más allá del azar de muestreo. DESeq2 estima una
# dispersión por gen (puntos) y ajusta una tendencia que cae con la
# media (línea): los genes con pocos conteos varían más entre
# réplicas. La línea es la tendencia que se usa para suavizar las
# estimaciones por gen.
disp_airway <- tibble(
  media = mcols(dds_airway)$baseMean,
  dispersion_gen = mcols(dds_airway)$dispGeneEst,
  dispersion_ajustada = mcols(dds_airway)$dispersion
)
disp_tendencia <- tibble(
  media = disp_airway$media,
  dispersion_tendencia = dispersionFunction(dds_airway)(disp_airway$media)
) %>%
  arrange(media)

g_dispersion_airway <- ggplot(disp_airway,
                              aes(x = media, y = dispersion_gen)) +
  geom_point(alpha = 0.35, size = 1.1, colour = col_principal) +
  geom_line(data = disp_tendencia,
            aes(x = media, y = dispersion_tendencia),
            colour = col_acento, linewidth = 1) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Dispersión por gen frente a la media de conteos (airway)",
       subtitle = "Puntos: estimación por gen; línea: tendencia ajustada por DESeq2",
       x = "Media de conteos normalizados (escala log10)",
       y = "Dispersión (adimensional)") +
  tema_publicacion

# Interpretación: El eje X es la media de conteos normalizados de
# cada gen (escala log10) y el eje Y es su dispersión, una cantidad
# adimensional que mide cuánto varía el gen entre réplicas más allá
# del azar de muestreo: una dispersión de 0.01 significa poca
# variación y una de 1 significa mucha. Los puntos forman una nube
# que cae de izquierda a derecha: los genes con pocos conteos
# (media por debajo de 10) tienen dispersiones muy repartidas,
# desde casi cero hasta 10, mientras que los genes con muchos
# conteos (media por encima de 1,000) se concentran entre 0.001 y
# 0.1. La línea es la tendencia que DESeq2 ajusta a esa nube y que
# usa para suavizar cada estimación por gen: sin ese suavizado,
# los genes con pocos conteos tendrían dispersiones tan mal
# estimadas que la prueba estadística no sería fiable. La nube se
# ensancha en la parte baja porque con pocos conteos la dispersión
# se estima con muy poca información; esa es la razón por la que el
# filtrado previo quita los genes con menos de 10 conteos en total.
# La banda horizontal de puntos pegada al mínimo de la escala son
# genes cuya dispersión estimada es casi cero: sus réplicas
# coinciden casi exactamente.

# --- Gráfico 2: MA (cambio frente a media) -------------------------------
# El gráfico MA pone en el eje X la abundancia media del gen y en
# el eje Y su cambio entre condiciones. Un gen sin cambio cae
# sobre la línea horizontal en cero; los genes diferenciales se
# separan hacia arriba o hacia abajo. Los puntos de color son los
# genes diferenciales con los umbrales del módulo.
g_ma_airway <- ggplot(de_airway,
                      aes(x = baseMean, y = log2FoldChange,
                          colour = direccion)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_hline(yintercept = 0, colour = col_tinta, linewidth = 0.6) +
  geom_hline(yintercept = c(-umbral_log2fc, umbral_log2fc),
             linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
  scale_x_log10() +
  scale_colour_manual(
    values = c("mayor con dexametasona" = col_acento,
               "menor con dexametasona" = col_principal,
               "sin cambio" = col_gris),
    name = NULL) +
  labs(title = "Gráfico MA: cambio por dexametasona frente a abundancia (airway)",
       subtitle = paste0("Genes diferenciales (padj < 0.05 y |log2FC| > 1): ",
                         n_de_airway, " de ", nrow(de_airway)),
       x = "Media de conteos normalizados (baseMean, escala log10)",
       y = expression(log[2]*"FC (tratado / control), adimensional")) +
  tema_publicacion

# Interpretación: El eje X es la media de conteos normalizados
# (baseMean) en escala log10 y el eje Y es el cambio de expresión
# en escala log2 (log2FC), una cantidad adimensional: log2FC = 1
# significa el doble de expresión con dexametasona y log2FC = -1
# significa la mitad. La línea horizontal continua marca el cero
# (sin cambio) y las líneas punteadas marcan los umbrales de
# |log2FC| = 1. La nube de puntos grises se centra en cero y se
# estrecha hacia la derecha: los genes con muchos conteos tienen
# cambios estimados más precisos, mientras que los genes con pocos
# conteos se dispersan más en vertical, porque su cambio se estima
# con menos información. Los puntos de color son los genes
# diferenciales: en magenta los que aumentan con dexametasona y en
# púrpura los que disminuyen. Hay más genes que aumentan (352) que
# genes que disminuyen (257), y los cambios más grandes (log2FC de
# 4.08 en el gen que más aumenta y de -3.25 en el que más
# disminuye) se dan en genes de abundancia baja y media, entre
# baseMean de 10 y 1,000: son genes que pasan de expresarse poco a
# expresarse bastante, o al revés. Esa forma de embudo es la
# esperada: con pocos conteos, un cambio de pocos conteos ya es un
# cambio grande en escala log2.

# --- Gráfico 3: volcán ----------------------------------------------------
# El volcán pone en el eje X el cambio (log2FC) y en el eje Y la
# evidencia estadística (-log10 del valor p ajustado). Los genes
# más interesantes están en las esquinas superiores: cambio grande
# y evidencia fuerte. Las líneas marcan los umbrales del módulo.
de_airway_volcan <- de_airway %>%
  mutate(menos_log10_padj = -log10(padj),
         orden_etiqueta = rank(-menos_log10_padj, ties.method = "first"),
         gen_etiqueta = if_else(
           orden_etiqueta <= 5 & diferencial,
           gen, NA_character_),
         # Alternar la etiqueta arriba/abajo para que no se encimen
         # los genes que quedan muy juntos en la parte superior.
         vjust_etiqueta = if_else(orden_etiqueta %% 2 == 1, -0.8, 1.8))
lim_x_volcan_airway <- c(
  min(de_airway_volcan$log2FoldChange, na.rm = TRUE) - 0.8,
  max(de_airway_volcan$log2FoldChange, na.rm = TRUE) + 0.8)
lim_y_volcan_airway <- c(
  0, max(de_airway_volcan$menos_log10_padj, na.rm = TRUE) * 1.08)
g_volcano_airway <- ggplot(de_airway_volcan,
                           aes(x = log2FoldChange,
                               y = menos_log10_padj,
                               colour = direccion)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_vline(xintercept = c(-umbral_log2fc, umbral_log2fc),
             linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
  geom_hline(yintercept = -log10(umbral_padj),
             linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
  geom_text(aes(label = gen_etiqueta, vjust = vjust_etiqueta),
            colour = col_tinta, size = 3,
            na.rm = TRUE, hjust = 0.5, check_overlap = TRUE) +
  scale_x_continuous(limits = lim_x_volcan_airway) +
  scale_y_continuous(limits = lim_y_volcan_airway) +
  scale_colour_manual(
    values = c("mayor con dexametasona" = col_acento,
               "menor con dexametasona" = col_principal,
               "sin cambio" = col_gris),
    name = NULL) +
  labs(title = "Volcán: dexametasona frente a control (airway)",
       subtitle = paste0("Genes diferenciales (padj < 0.05 y |log2FC| > 1): ",
                         n_de_airway, " de ", nrow(de_airway)),
       x = expression(log[2]*"FC (tratado / control), adimensional"),
       y = expression(-log[10]*"(valor p ajustado), adimensional")) +
  tema_publicacion

# Interpretación: El eje X es el cambio de expresión en escala log2
# (log2FC, adimensional) y el eje Y es -log10 del valor p ajustado
# (padj, también adimensional): cuanto más alto está un punto, más
# fuerte es la evidencia de que su cambio es real. Las líneas
# punteadas marcan los umbrales del módulo (|log2FC| = 1 y
# padj = 0.05). Los puntos grises son genes sin cambio: forman la
# base ancha del volcán, centrada en cero y con valores de
# -log10(padj) bajos. Los puntos de color en las esquinas
# superiores son los genes diferenciales: en magenta, a la derecha,
# los que aumentan con dexametasona; en púrpura, a la izquierda,
# los que disminuyen. La esquina superior derecha llega más alto
# que la izquierda: los genes que más aumentan tienen también los
# valores p ajustados más pequeños, es decir, la evidencia más
# fuerte. Los cinco genes etiquetados son los de menor padj entre
# los diferenciales; el gen con la evidencia más fuerte es el que
# está más arriba del gráfico. La forma de volcán aparece porque
# los genes con cambio grande y evidencia fuerte son pocos, y la
# mayoría de los genes no cambia.

# --- Gráfico 4: PCA de las muestras --------------------------------------
# El PCA resume la variación entre muestras en dos ejes. Si las
# réplicas de la misma condición se agrupan y las condiciones se
# separan, la mayor parte de la variación del experimento es el
# tratamiento. Se usa la transformación de estabilización de la
# varianza (vst), que pone a todos los genes en una escala
# comparable antes de calcular las distancias.
vsd_airway <- vst(dds_airway, blind = FALSE)
pca_airway <- plotPCA(vsd_airway, intgroup = c("dex", "cell"),
                      returnData = TRUE)
var_airway <- round(100 * attr(pca_airway, "percentVar"))
g_pca_airway <- ggplot(pca_airway, aes(x = PC1, y = PC2, colour = dex,
                                       shape = cell)) +
  geom_point(size = 3.5, stroke = 1.1) +
  scale_colour_manual(values = c(untrt = col_control, trt = col_acento),
                      name = "Tratamiento",
                      labels = c(untrt = "Control", trt = "Dexametasona")) +
  scale_shape_discrete(name = "Línea celular") +
  labs(title = "PCA de las muestras (airway)",
       subtitle = paste0("Datos transformados con vst; ",
                         "PC1: ", var_airway[1], "%; PC2: ",
                         var_airway[2], "% de la varianza"),
       x = paste0("PC1 (", var_airway[1], "% de la varianza, adimensional)"),
       y = paste0("PC2 (", var_airway[2], "% de la varianza, adimensional)")) +
  tema_publicacion +
  theme(legend.box = "vertical")

# Interpretación: Los ejes son las dos primeras componentes
# principales (PC1 y PC2), combinaciones de la expresión de todos
# los genes que capturan la mayor parte de la variación entre
# muestras. Son cantidades adimensionales y sus porcentajes dicen
# cuánta de la variación total explica cada eje: PC1 explica la
# mayor parte y PC2 la siguiente. Cada punto es una muestra: el
# color indica el tratamiento (verde control, magenta
# dexametasona) y la forma indica la línea celular. Las muestras se
# separan sobre todo por el eje horizontal (PC1): a la izquierda
# quedan los controles y a la derecha los tratados, con las cuatro
# líneas celulares repartidas a lo largo del eje vertical. Eso
# significa que la mayor fuente de variación del experimento es el
# tratamiento, no la línea celular, que es justo lo que el diseño
# quería medir. Las réplicas de la misma condición quedan cerca
# entre sí, lo que indica que la variación entre réplicas es menor
# que la variación entre condiciones; si las réplicas estuvieran
# mezcladas, el análisis diferencial no podría distinguir el efecto
# del tratamiento del ruido.

# --- Gráfico 5: distancias entre muestras --------------------------------
# La matriz de distancias euclidianas entre muestras, calculada
# sobre los datos transformados con vst, dice qué muestras se
# parecen entre sí. Dos réplicas de la misma condición deben estar
# más cerca entre sí que de las muestras de la otra condición.
dists_airway <- as.matrix(dist(t(assay(vsd_airway))))
dists_airway_df <- as_tibble(dists_airway, rownames = "muestra_a") %>%
  pivot_longer(-muestra_a, names_to = "muestra_b",
               values_to = "distancia") %>%
  mutate(muestra_a = factor(muestra_a, levels = colnames(dists_airway)),
         muestra_b = factor(muestra_b, levels = colnames(dists_airway)),
         etiqueta = sprintf("%.0f", distancia))
g_distancia_airway <- ggplot(dists_airway_df,
                             aes(x = muestra_a, y = muestra_b,
                                 fill = distancia)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = etiqueta,
                colour = distancia > median(distancia)),
            size = 3) +
  scale_fill_gradientn(colours = grad_calor, name = "Distancia") +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = col_tinta),
                      guide = "none") +
  labs(title = "Distancias entre muestras (airway)",
       subtitle = "Distancia euclidiana sobre datos transformados con vst",
       x = "Muestra", y = "Muestra") +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Interpretación: Los dos ejes listan las 8 muestras y cada casilla
# es la distancia euclidiana entre dos muestras, calculada sobre
# los conteos transformados con vst. La distancia es adimensional:
# vale 0 en la diagonal (una muestra consigo misma) y crece cuanto
# más distinta es la expresión global entre dos muestras. El color
# va de claro (cerca) a oscuro (lejos). La matriz es simétrica y se
# distinguen dos bloques: las distancias entre dos controles van de
# 33 a 40 y las distancias entre dos tratados van de 34 a 46,
# mientras que las distancias entre un control y un tratado van de
# 41 a 59. Los rangos se solapan un poco, así que los bloques no son
# tajantes, pero en promedio un par del mismo tratamiento está más
# cerca que un par de tratamientos distintos. Eso confirma lo que
# mostró el PCA: el tratamiento es la mayor fuente de diferencias
# entre muestras. En cambio, dos muestras de la misma línea celular
# con distinto tratamiento (por ejemplo, SRR1039508 y SRR1039509,
# distancia 43) no están más cerca que dos muestras de líneas
# distintas con el mismo tratamiento (por ejemplo, SRR1039508 y
# SRR1039512, distancia 35): compartir la línea celular pesa menos
# que compartir el tratamiento. Si una muestra quedara lejos de sus
# propias réplicas, habría que revisarla antes de seguir: podría
# ser un error de etiquetado o una muestra de mala calidad.

# --- Gráfico 6: mapa de calor de los 30 genes más diferenciales ---------
# El mapa de calor muestra, para los genes con la evidencia más
# fuerte, cómo cambia su expresión en cada muestra. Cada fila es un
# gen y cada columna una muestra; el color es la expresión
# transformada con vst y centrada por gen (puntuación z): magenta
# significa por encima de la media del gen y púrpura claro por
# debajo. Los genes se ordenan por su cambio (de mayor aumento a
# mayor disminución) y las muestras por tratamiento.
top30_airway <- de_airway %>%
  filter(!is.na(padj)) %>%
  arrange(padj) %>%
  slice_head(n = 30)
mat_top_airway <- assay(vsd_airway)[top30_airway$gen, ]
mat_top_airway <- mat_top_airway[, order(colData(vsd_airway)$dex)]
z_top_airway <- t(scale(t(mat_top_airway)))
z_top_airway_df <- as_tibble(z_top_airway, rownames = "gen") %>%
  pivot_longer(-gen, names_to = "muestra", values_to = "z") %>%
  mutate(gen = factor(gen, levels = rev(top30_airway$gen)),
         muestra = factor(muestra, levels = colnames(mat_top_airway)))
g_heatmap_airway <- ggplot(z_top_airway_df,
                           aes(x = muestra, y = gen, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradientn(colours = grad_calor,
                       name = "Expresión\n(puntuación z)") +
  labs(title = "Los 30 genes con la evidencia más fuerte (airway)",
       subtitle = paste0("Expresión transformada con vst, centrada por gen; ",
                         "columnas ordenadas por tratamiento: control (izquierda), ",
                         "dexametasona (derecha)"),
       x = "Muestra", y = "Gen") +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 7))

# Interpretación: El eje X lista las 8 muestras, ordenadas por
# tratamiento (primero los controles y luego los tratados), y el
# eje Y lista los 30 genes con el valor p ajustado más pequeño,
# ordenados por ese valor p, de menor a mayor. Cada casilla es la
# expresión del gen en esa muestra, transformada con vst y centrada
# por gen (puntuación z, adimensional): un valor positivo, en
# magenta, significa que el gen se expresa en esa muestra por
# encima de su propia media, y un valor negativo, en púrpura claro,
# por debajo. Como las filas están ordenadas por valor p y no por
# la dirección del cambio, los dos sentidos se mezclan en el mapa:
# en la parte superior predominan los genes que aumentan con
# dexametasona (magenta a la derecha), en el bloque central los que
# disminuyen (magenta a la izquierda) y en la parte inferior vuelven
# a predominar los que aumentan. Dentro de cada fila el color es
# parejo entre las cuatro réplicas del mismo tratamiento, lo que
# confirma que el cambio es consistente y no depende de una sola
# muestra. Este es el patrón que se espera de un tratamiento con
# efecto real: el mismo gen cambia en la misma dirección en todas
# las réplicas.

# Exportar los gráficos de la Parte A en PNG a 300 dpi.
ggsave("07_dispersion_airway.png", g_dispersion_airway,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_ma_airway.png", g_ma_airway,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_volcano_airway.png", g_volcano_airway,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_pca_airway.png", g_pca_airway,
       width = 8.5, height = 5.5, dpi = 300, bg = "white")
ggsave("07_distancia_airway.png", g_distancia_airway,
       width = 8, height = 6, dpi = 300, bg = "white")
ggsave("07_heatmap_top_airway.png", g_heatmap_airway,
       width = 8.5, height = 7, dpi = 300, bg = "white")

# --------------------------------------------------------------------------
# 3. Parte B. Chlorella vulgaris: EMS y UV frente a WT
# --------------------------------------------------------------------------
# En el proyecto de la serie, las 6 corridas de PRJNA378177 son tres
# condiciones con dos réplicas cada una: WT (silvestre, control),
# EMS (mutagénesis química con metanosulfonato de etilo) y UV
# (mutagénesis física con luz ultravioleta). La matriz de conteos
# es la de Salmon a nivel de transcrito, con una columna por
# corrida. La tabla de diseño es la del Módulo 02.
# Los conteos de Salmon son estimados y no siempre enteros; DESeq2
# modela conteos enteros, así que se redondean al entero más
# cercano antes de construir el DESeqDataSet. El redondeo no cambia
# ningún resultado en la práctica: la diferencia entre 11.4 y 11
# lecturas es menor que la variación entre réplicas.
matriz_chlorella <- read_csv("07_matriz_conteos_chlorella.csv",
                             show_col_types = FALSE)
disenho_chlorella <- read_csv("02_muestras_chlorella_sra.csv",
                              show_col_types = FALSE)
cat("Matriz de Chlorella: ", nrow(matriz_chlorella),
    " transcritos x ", ncol(matriz_chlorella) - 1, " muestras\n", sep = "")
print(disenho_chlorella %>% select(muestra, condicion, replica, corrida))

conteos_chlorella <- matriz_chlorella %>%
  column_to_rownames("transcrito") %>%
  as.matrix() %>%
  round()
stopifnot(all(colnames(conteos_chlorella) %in% disenho_chlorella$corrida))
coldata_chlorella <- disenho_chlorella %>%
  filter(corrida %in% colnames(conteos_chlorella)) %>%
  arrange(match(corrida, colnames(conteos_chlorella))) %>%
  mutate(condicion = factor(condicion, levels = c("WT", "EMS", "UV")),
         muestra = factor(muestra)) %>%
  column_to_rownames("corrida")
stopifnot(all(rownames(coldata_chlorella) == colnames(conteos_chlorella)))
cat("Tamaño de librería por muestra (suma de conteos):\n")
print(colSums(conteos_chlorella))

# --------------------------------------------------------------------------
# 3.1 El DESeqDataSet de Chlorella y el filtrado previo
# --------------------------------------------------------------------------
# El diseño es ~condicion: la única variable que explica las
# diferencias entre muestras es la condición (WT, EMS o UV), con WT
# como referencia. Se filtran los transcritos con menos de 10
# conteos en total entre las 6 muestras, igual que en la Parte A.
dds_chlorella <- DESeqDataSetFromMatrix(
  countData = conteos_chlorella,
  colData = coldata_chlorella,
  design = ~ condicion
)
conservar_chlorella <- rowSums(counts(dds_chlorella)) >= 10
cat("Transcritos de Chlorella tras el filtrado previo: ",
    sum(conservar_chlorella), " de ", nrow(dds_chlorella), "\n", sep = "")
dds_chlorella <- dds_chlorella[conservar_chlorella, ]

# --------------------------------------------------------------------------
# 3.2 Correr DESeq2 y los dos contrastes
# --------------------------------------------------------------------------
# Con dos réplicas por condición, la dispersión de cada gen se
# estima con poca información y DESeq2 se apoya más en la
# tendencia; por eso los resultados de Chlorella tienen menos
# potencia que los de airway (4 réplicas). Los dos contrastes se
# comparan contra el mismo control WT: UV frente a WT y EMS
# frente a WT. Cada contraste produce su propia tabla de
# resultados, con su propio cambio contraído con lfcShrink.
dds_chlorella <- DESeq(dds_chlorella)
cat("Factores de tamaño (Chlorella):\n")
print(round(sizeFactors(dds_chlorella), 3))

resultados_chlorella <- function(contraste, nombre) {
  res_shr <- lfcShrink(dds_chlorella,
                       coef = paste0("condicion_", contraste, "_vs_WT"),
                       type = "normal")
  res_shr <- res_shr[order(res_shr$padj), ]
  tabla <- as_tibble(res_shr, rownames = "transcrito") %>%
    mutate(diferencial = !is.na(padj) & padj < umbral_padj &
             abs(log2FoldChange) > umbral_log2fc,
           direccion = case_when(
             diferencial & log2FoldChange > 0 ~ "mayor que WT",
             diferencial & log2FoldChange < 0 ~ "menor que WT",
             TRUE ~ "sin cambio"))
  cat("Genes diferenciales (", nombre, ", padj < 0.05 y |log2FC| > 1): ",
      sum(tabla$diferencial), " (",
      sum(tabla$direccion == "mayor que WT"), " mayor y ",
      sum(tabla$direccion == "menor que WT"), " menor que WT)\n", sep = "")
  write_csv(tabla, paste0("07_resultados_chlorella_", nombre, ".csv"))
  tabla
}

de_uv <- resultados_chlorella("UV", "uv")
de_ems <- resultados_chlorella("EMS", "ems")

# Resumen de los tres contrastes del módulo (airway + Chlorella).
# genes_probados es el número de genes que pasaron el filtrado
# previo; genes_con_padj es cuántos tienen un padj calculado. La
# diferencia es el filtrado independiente de results(): DESeq2 no
# calcula padj para los genes de conteo medio más bajo cuando eso
# aumenta la potencia del contraste. El umbral óptimo depende de
# cada contraste, por eso UV deja solo 684 con padj y EMS 2,420.
resumen_de <- tibble(
  contraste = c("airway: dex vs control", "Chlorella: UV vs WT",
                "Chlorella: EMS vs WT"),
  genes_probados = c(nrow(res_airway_shr), nrow(de_uv), nrow(de_ems)),
  genes_con_padj = c(sum(!is.na(de_airway$padj)),
                     sum(!is.na(de_uv$padj)),
                     sum(!is.na(de_ems$padj))),
  genes_diferenciales = c(n_de_airway, sum(de_uv$diferencial),
                          sum(de_ems$diferencial)),
  mayor_expresion = c(n_up_airway,
                      sum(de_uv$direccion == "mayor que WT"),
                      sum(de_ems$direccion == "mayor que WT")),
  menor_expresion = c(n_down_airway,
                      sum(de_uv$direccion == "menor que WT"),
                      sum(de_ems$direccion == "menor que WT"))
)
write_csv(resumen_de, "07_resumen_expresion_diferencial.csv")
print(resumen_de)

# Transcritos que cambian en los dos tratamientos de Chlorella.
comunes <- de_uv %>%
  filter(diferencial) %>%
  select(transcrito, log2FC_UV = log2FoldChange) %>%
  inner_join(de_ems %>% filter(diferencial) %>%
               select(transcrito, log2FC_EMS = log2FoldChange),
             by = "transcrito")
cat("Transcritos diferenciales en UV y en EMS a la vez: ",
    nrow(comunes), "\n", sep = "")
if (nrow(comunes) > 0) {
  cat("De ellos, cambian en la misma dirección: ",
      sum(sign(comunes$log2FC_UV) == sign(comunes$log2FC_EMS)), "\n",
      sep = "")
  print(comunes)
}

# --------------------------------------------------------------------------
# 3.3 Gráficos de la Parte B (Chlorella)
# --------------------------------------------------------------------------
# Todos los gráficos se exportan al final de esta sección con
# ggsave() activo, en PNG a 300 dpi.
vsd_chlorella <- vst(dds_chlorella, blind = FALSE)

# --- Gráfico 7: PCA de Chlorella ------------------------------------------
pca_chlorella <- plotPCA(vsd_chlorella, intgroup = "condicion",
                         returnData = TRUE)
var_chlorella <- round(100 * attr(pca_chlorella, "percentVar"))
g_pca_chlorella <- ggplot(pca_chlorella,
                          aes(x = PC1, y = PC2, colour = condicion,
                              shape = condicion)) +
  geom_point(size = 4, stroke = 1.1) +
  scale_colour_manual(
    values = c(WT = col_control, EMS = col_principal, UV = col_acento),
    name = "Condición") +
  scale_shape_manual(values = c(WT = 21, EMS = 22, UV = 24),
                     name = "Condición") +
  labs(title = expression(PCA*" de las muestras de "*italic("Chlorella vulgaris")),
       subtitle = paste0("Datos transformados con vst; ",
                         "PC1: ", var_chlorella[1], "%; PC2: ",
                         var_chlorella[2], "% de la varianza"),
       x = paste0("PC1 (", var_chlorella[1], "% de la varianza, adimensional)"),
       y = paste0("PC2 (", var_chlorella[2], "% de la varianza, adimensional)")) +
  tema_publicacion

# Interpretación: Los ejes son las dos primeras componentes
# principales (PC1 y PC2), cantidades adimensionales que resumen la
# variación de la expresión de todos los transcritos. Cada punto es
# una muestra: el color y la forma indican la condición (WT en
# verde, EMS en púrpura, UV en magenta). Las dos réplicas de cada
# condición quedan juntas, y las tres condiciones forman tres
# grupos separados: WT y UV se separan sobre todo a lo largo de
# PC1 (39% de la varianza) y EMS se separa de ambas sobre todo a
# lo largo de PC2 (29%). Eso significa que la mayor parte de la
# variación entre muestras es la condición, no la variación entre
# réplicas, y que los dos tratamientos cambian el transcriptoma en
# direcciones distintas. Si las réplicas de una condición quedaran
# separadas, el análisis diferencial de esa condición no sería
# fiable.

# --- Gráficos 8 y 9: volcanes de Chlorella --------------------------------
# Un volcán por contraste, con los mismos umbrales y colores que en
# la Parte A. Se etiquetan los 5 transcritos con el valor p
# ajustado más pequeño entre los diferenciales de cada contraste.
volcan_chlorella <- function(tabla, titulo) {
  tabla_volcan <- tabla %>%
    filter(!is.na(padj)) %>%
    mutate(menos_log10_padj = -log10(padj),
           orden_etiqueta = rank(-menos_log10_padj, ties.method = "first"),
           transcrito_etiqueta = if_else(
             orden_etiqueta <= 5 & diferencial,
             transcrito, NA_character_),
           vjust_etiqueta = if_else(orden_etiqueta %% 2 == 1, -0.8, 1.8))
  lim_x <- c(min(tabla_volcan$log2FoldChange, na.rm = TRUE) - 0.8,
             max(tabla_volcan$log2FoldChange, na.rm = TRUE) + 0.8)
  lim_y <- c(0, max(tabla_volcan$menos_log10_padj, na.rm = TRUE) * 1.08)
  ggplot(tabla_volcan, aes(x = log2FoldChange, y = menos_log10_padj,
                           colour = direccion)) +
    geom_point(alpha = 0.55, size = 1.3) +
    geom_vline(xintercept = c(-umbral_log2fc, umbral_log2fc),
               linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
    geom_hline(yintercept = -log10(umbral_padj),
               linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
    geom_text(aes(label = transcrito_etiqueta, vjust = vjust_etiqueta),
              colour = col_tinta,
              size = 2.8, na.rm = TRUE, hjust = 0.5,
              check_overlap = TRUE) +
    scale_x_continuous(limits = lim_x) +
    scale_y_continuous(limits = lim_y) +
    scale_colour_manual(
      values = c("mayor que WT" = col_acento,
                 "menor que WT" = col_principal,
                 "sin cambio" = col_gris),
      name = NULL) +
    labs(title = titulo,
         subtitle = paste0("Genes diferenciales (padj < 0.05 y |log2FC| > 1): ",
                           sum(tabla$diferencial), " de ",
                           nrow(tabla), " probados"),
         x = expression(log[2]*"FC (tratamiento / WT), adimensional"),
         y = expression(-log[10]*"(valor p ajustado), adimensional")) +
    tema_publicacion
}
g_volcano_uv <- volcan_chlorella(
  de_uv, expression("Volcán: UV frente a WT en "*italic("Chlorella vulgaris")))
g_volcano_ems <- volcan_chlorella(
  de_ems, expression("Volcán: EMS frente a WT en "*italic("Chlorella vulgaris")))

# Interpretación (UV): El eje X es el cambio de expresión en escala
# log2 (adimensional) y el eje Y es -log10 del valor p ajustado
# (adimensional). Los puntos grises son transcritos sin cambio y
# forman la base del volcán; los puntos de color son los
# diferenciales: en magenta los que aumentan con UV y en púrpura
# los que disminuyen. El volcán de UV es asimétrico: hay más
# transcritos que aumentan (7) que transcritos que disminuyen (3),
# lo que indica que la UV enciende más genes de los que apaga en
# esta submuestra. Los cinco transcritos etiquetados son los de
# menor padj entre los diferenciales. La evidencia es más débil que
# en airway: con dos réplicas por condición, pocos transcritos
# llegan a valores de -log10(padj) altos, y por eso el volcán
# queda bajo.
# Interpretación (EMS): El volcán de EMS tiene la misma lectura
# que el de UV, con los mismos ejes y umbrales. Aquí hay menos
# transcritos diferenciales que en UV: el EMS cambia menos el
# transcriptoma que la UV en estas submuestras, algo coherente con
# el PCA, donde EMS se separa de WT y de UV en su propia dirección
# (PC2). También aquí predominan los transcritos que aumentan (7) frente a los que disminuyen
# (1). Los transcritos diferenciales en los dos tratamientos a la
# vez son los candidatos a una respuesta común a la mutagénesis, y
# se listan en la consola al final de la sección 3.2.

# --- Gráfico 10: MA de UV frente a WT --------------------------------------
# Los transcritos sin padj (filtrado independiente) no se dibujan:
# su cambio no se puede declarar diferencial en ningún caso.
g_ma_chlorella_uv <- ggplot(de_uv %>% filter(!is.na(padj)),
                            aes(x = baseMean, y = log2FoldChange,
                                colour = direccion)) +
  geom_point(alpha = 0.55, size = 1.3) +
  geom_hline(yintercept = 0, colour = col_tinta, linewidth = 0.6) +
  geom_hline(yintercept = c(-umbral_log2fc, umbral_log2fc),
             linetype = "dashed", colour = col_violeta, linewidth = 0.6) +
  scale_x_log10() +
  scale_colour_manual(
    values = c("mayor que WT" = col_acento,
               "menor que WT" = col_principal,
               "sin cambio" = col_gris),
    name = NULL) +
  labs(title = expression("Gráfico MA: UV frente a WT en "*italic("Chlorella vulgaris")),
       subtitle = paste0("Transcritos diferenciales (padj < 0.05 y |log2FC| > 1): ",
                         sum(de_uv$diferencial), " de ",
                         nrow(de_uv), " probados"),
       x = "Media de conteos normalizados (baseMean, escala log10)",
       y = expression(log[2]*"FC (UV / WT), adimensional")) +
  tema_publicacion

# Interpretación: El eje X es la media de conteos normalizados
# (baseMean) en escala log10 y el eje Y es el cambio en escala log2
# (adimensional). La nube gris se centra en cero y se estrecha
# hacia la derecha, igual que en airway: los transcritos con muchos
# conteos tienen el cambio mejor estimado. Los puntos de color son
# los diferenciales de UV frente a WT. A diferencia de airway, aquí
# la nube llega menos alto en vertical: los cambios grandes son
# pocos y la mayoría de los transcritos diferenciales están entre
# |log2FC| de 1 y 3. En la parte izquierda del gráfico, con
# baseMean por debajo de 10, casi no hay puntos de color: son los
# transcritos con tan pocos conteos que, aunque su cambio parezca
# grande, la evidencia no alcanza para declararlos diferenciales.
# Eso es el filtrado independiente de DESeq2 trabajando: con pocos
# conteos, el valor p ajustado se queda por encima de 0.05.

# --- Gráfico 11: genes diferenciales por contraste -------------------------
resumen_largo <- resumen_de %>%
  filter(contraste != "airway: dex vs control") %>%
  select(contraste, mayor_expresion, menor_expresion) %>%
  pivot_longer(c(mayor_expresion, menor_expresion),
               names_to = "direccion", values_to = "n") %>%
  mutate(direccion = recode(direccion,
                            mayor_expresion = "Mayor que WT",
                            menor_expresion = "Menor que WT"),
         contraste = recode(contraste,
                            "Chlorella: UV vs WT" = "UV frente a WT",
                            "Chlorella: EMS vs WT" = "EMS frente a WT"))
g_genes_de <- ggplot(resumen_largo,
                     aes(x = contraste, y = n, fill = direccion)) +
  geom_col(colour = col_tinta, linewidth = 0.55) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5),
            colour = "white", fontface = "bold", size = 4) +
  scale_fill_manual(values = c("Mayor que WT" = col_acento,
                               "Menor que WT" = col_principal),
                    name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = expression("Transcritos diferenciales en "*italic("Chlorella vulgaris")),
       subtitle = "padj < 0.05 y |log2FC| > 1, por contraste contra WT",
       x = "Contraste",
       y = "Número de transcritos") +
  tema_publicacion

# Interpretación: El eje X lista los dos contrastes contra WT y el
# eje Y cuenta cuántos transcritos son diferenciales en cada uno
# (número de transcritos, sin unidades). Cada barra se divide en
# dos: en magenta los transcritos que aumentan respecto a WT y en
# púrpura los que disminuyen. La barra de UV es más alta que la de
# EMS: la UV cambia más el transcriptoma que el EMS en estas
# submuestras. En los dos contrastes, la parte magenta es mayor que
# la púrpura: ambos tratamientos encienden más transcritos de los
# que apagan. La comparación es directa porque los dos contrastes
# usan el mismo control WT, los mismos umbrales y el mismo número
# de réplicas; si un contraste tuviera más réplicas que el otro,
# la comparación ya no sería justa, porque más réplicas dan más
# potencia para detectar cambios.

# --- Gráfico 12: mapa de calor de los transcritos más diferenciales (UV) ---
top30_uv <- de_uv %>%
  filter(!is.na(padj)) %>%
  arrange(padj) %>%
  slice_head(n = 30)
mat_top_uv <- assay(vsd_chlorella)[top30_uv$transcrito, ]
mat_top_uv <- mat_top_uv[, order(coldata_chlorella$condicion)]
z_top_uv <- t(scale(t(mat_top_uv)))
z_top_uv_df <- as_tibble(z_top_uv, rownames = "transcrito") %>%
  pivot_longer(-transcrito, names_to = "muestra", values_to = "z") %>%
  mutate(transcrito = factor(transcrito, levels = rev(top30_uv$transcrito)),
         muestra = factor(muestra, levels = colnames(mat_top_uv)))
g_heatmap_chlorella <- ggplot(z_top_uv_df,
                              aes(x = muestra, y = transcrito, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradientn(colours = grad_calor,
                       name = "Expresión\n(puntuación z)") +
  labs(title = expression("Los 30 transcritos con la evidencia más fuerte (UV frente a WT)"),
       subtitle = "Expresión (vst) centrada por transcrito; columnas por condición: WT, EMS, UV",
       x = "Muestra", y = "Transcrito") +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 6.5))

# Interpretación: El eje X lista las 6 muestras, ordenadas por
# condición (WT, EMS, UV), y el eje Y lista los 30 transcritos con
# el valor p ajustado más pequeño en el contraste UV frente a WT,
# ordenados por su valor p ajustado, de menor a mayor. Cada casilla
# es la expresión del transcrito en esa muestra, transformada con
# vst y centrada por transcrito (puntuación z, adimensional). Como
# las filas están ordenadas por valor p y no por la dirección del
# cambio, los dos sentidos se mezclan en el mapa: hay filas en
# magenta en UV y en claro en WT (transcritos que aumentan con UV)
# y filas con el patrón contrario (transcritos que disminuyen con
# UV). Las muestras EMS quedan en medio, con colores intermedios:
# la mayoría de estos transcritos también cambian con EMS, pero
# menos que con UV, lo que concuerda con que EMS sea un tratamiento
# más suave. Dentro de cada condición, las dos réplicas tienen
# colores parecidos, así que el cambio es consistente entre
# réplicas. Los IDs de Trinity no dicen qué gen es cada
# transcrito: eso lo resolverá la anotación funcional del
# Módulo 09.

# Exportar los gráficos de la Parte B en PNG a 300 dpi.
ggsave("07_pca_chlorella.png", g_pca_chlorella,
       width = 8.5, height = 5.5, dpi = 300, bg = "white")
ggsave("07_volcano_chlorella_uv.png", g_volcano_uv,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_volcano_chlorella_ems.png", g_volcano_ems,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_ma_chlorella_uv.png", g_ma_chlorella_uv,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_genes_de_chlorella.png", g_genes_de,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave("07_heatmap_top_chlorella.png", g_heatmap_chlorella,
       width = 8.5, height = 7, dpi = 300, bg = "white")

# --------------------------------------------------------------------------
# 4. Qué aprendimos
# --------------------------------------------------------------------------
#   - La expresión diferencial compara conteos entre condiciones con
#     un modelo estadístico por gen: DESeq2 normaliza las librerías
#     con el factor de tamaño (mediana de razones), modela cada gen
#     con una binomial negativa (media y dispersión) y prueba el
#     cambio con la prueba de Wald, ajustando los valores p por
#     pruebas múltiples (Benjamini-Hochberg).
#   - La dispersión cae con la media de conteos: los genes con pocos
#     conteos varían más entre réplicas, y DESeq2 suaviza su
#     dispersión con la tendencia para que la prueba sea fiable.
#   - El gráfico MA muestra el cambio frente a la abundancia: los
#     genes con muchos conteos tienen el cambio mejor estimado y la
#     nube se estrecha hacia la derecha. El volcán muestra el cambio
#     frente a la evidencia: los genes interesantes están en las
#     esquinas superiores.
#   - El PCA y el mapa de calor de distancias dicen si las réplicas
#     se agrupan por condición: en airway, el tratamiento separa las
#     muestras en PC1; en Chlorella, las tres condiciones se separan
#     y las réplicas quedan juntas.
#   - Con dexametasona, airway tiene cientos de genes diferenciales
#     con evidencia fuerte; con dos réplicas por condición,
#     Chlorella tiene menos genes diferenciales y evidencia más
#     débil, y la UV cambia más el transcriptoma que el EMS.
#   - lfcShrink contrae los cambios de los genes con pocos conteos:
#     sin esa contracción, los cambios más grandes serían justo los
#     de los genes peor medidos.
#   - DESeq2 usa conteos, no TPM: el TPM sirve para comparar
#     abundancias, pero la prueba estadística necesita los conteos
#     crudos y su modelo de dispersión.
