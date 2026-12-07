# 07_construir_matriz_conteos.R — Matriz de conteos de Chlorella
# para el Módulo 07, a partir de los 6 quant.sf de Salmon.
# Uso: Rscript 07_construir_matriz_conteos.R
# Lee salmon_SRR5314136/quant.sf, salmon_SRR5314137/quant.sf (del
# Módulo 06), salmon_SRR5314138/quant.sf, salmon_SRR5314139/quant.sf,
# salmon_SRR5314140/quant.sf y salmon_SRR5314141/quant.sf, los junta
# con tximport (Bioconductor, a nivel de transcrito) y escribe:
#   - 07_matriz_conteos_chlorella.csv  conteos estimados por transcrito
#   - 07_matriz_tpm_chlorella.csv      TPM por transcrito
#   - 07_resumen_cuantificacion_6_muestras.csv  resumen por corrida
# Los conteos de Salmon son estimados y no siempre enteros; se
# guardan tal cual y el Módulo 07 los redondea al construir el
# DESeqDataSet.

suppressWarnings(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))
suppressMessages(library(tidyverse))
suppressMessages(library(tximport))

corridas <- c("SRR5314136", "SRR5314137", "SRR5314138",
              "SRR5314139", "SRR5314140", "SRR5314141")
archivos <- file.path(paste0("salmon_", corridas), "quant.sf")
names(archivos) <- corridas
faltantes <- archivos[!file.exists(archivos)]
if (length(faltantes) > 0) {
  stop("Faltan estos quant.sf; corre antes 07_cuantificar_6_muestras.sh: ",
       paste(faltantes, collapse = ", "))
}

txi <- tximport(archivos, type = "salmon", txOut = TRUE)
matriz_conteos <- as_tibble(txi$counts, rownames = "transcrito")
matriz_tpm <- as_tibble(txi$abundance, rownames = "transcrito")
cat("Transcritos: ", nrow(matriz_conteos), "\n", sep = "")
cat("Suma de TPM por muestra (debe ser 1,000,000):\n")
print(round(colSums(txi$abundance), 1))
cat("Suma de conteos estimados por muestra:\n")
print(round(colSums(txi$counts), 1))
cat("Transcritos con TPM > 0 en cada muestra:\n")
print(colSums(txi$abundance > 0))

resumen <- tibble(
  corrida = corridas,
  transcritos_tpm_mayor_0 = colSums(txi$abundance > 0),
  suma_tpm = colSums(txi$abundance),
  suma_conteos = colSums(txi$counts)
)
write_csv(matriz_conteos, "07_matriz_conteos_chlorella.csv")
write_csv(matriz_tpm, "07_matriz_tpm_chlorella.csv")
write_csv(resumen, "07_resumen_cuantificacion_6_muestras.csv")
print(resumen)
cat("Matrices escritas: 07_matriz_conteos_chlorella.csv y ",
    "07_matriz_tpm_chlorella.csv\n", sep = "")
