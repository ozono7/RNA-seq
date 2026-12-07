# 07_submuestrear.R — Submuestra de 100,000 pares de lecturas
# con semilla fija, con el método del Módulo 05 (ShortRead).
# Uso: Rscript 07_submuestrear.R SRR5314136
# Lee limpieza/fastp/<corrida>_1.clean.fq.gz y
# limpieza/fastp/<corrida>_2.clean.fq.gz y escribe
# submuestras/<corrida>_sub100k_1.fq.gz y
# submuestras/<corrida>_sub100k_2.fq.gz con los mismos 100,000
# pares en los dos archivos (semilla 20261113, la del Módulo 05).

suppressWarnings(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))
suppressMessages(library(ShortRead))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Uso: Rscript 07_submuestrear.R <corrida>, por ejemplo SRR5314136")
}
corrida <- args[1]
semilla_submuestra <- 20261113
n_pares_submuestra <- 100000

limpio_r1 <- file.path("limpieza", "fastp",
                       paste0(corrida, "_1.clean.fq.gz"))
limpio_r2 <- file.path("limpieza", "fastp",
                       paste0(corrida, "_2.clean.fq.gz"))
sub_r1 <- file.path("submuestras", paste0(corrida, "_sub100k_1.fq.gz"))
sub_r2 <- file.path("submuestras", paste0(corrida, "_sub100k_2.fq.gz"))

fq_r1 <- readFastq(dirname(limpio_r1), pattern = basename(limpio_r1))
fq_r2 <- readFastq(dirname(limpio_r2), pattern = basename(limpio_r2))
n_total <- length(fq_r1)
if (length(fq_r2) != n_total) {
  stop("R1 y R2 tienen distinto número de lecturas en ", corrida)
}
set.seed(semilla_submuestra)
indices <- sort(sample(n_total,
                       size = min(n_pares_submuestra, n_total)))
sub_r1_sin_gz <- sub(".gz$", "", sub_r1)
sub_r2_sin_gz <- sub(".gz$", "", sub_r2)
# ShortRead 1.60 comprime por defecto (compress = TRUE) aunque el
# archivo no termine en .gz; se escribe sin comprimir y se comprime
# después con gzip, para que el archivo final tenga una sola capa.
writeFastq(fq_r1[indices], sub_r1_sin_gz, mode = "w", compress = FALSE)
writeFastq(fq_r2[indices], sub_r2_sin_gz, mode = "w", compress = FALSE)
system2("gzip", args = c("-f", sub_r1_sin_gz, sub_r2_sin_gz))
cat(corrida, ": submuestra de ", length(indices), " pares de ",
    n_total, " totales (semilla ", semilla_submuestra, ")\n", sep = "")
