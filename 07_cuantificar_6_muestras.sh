#!/bin/bash
# Cuantificación con Salmon de las 6 corridas de RNA-seq de
# Chlorella vulgaris (PRJNA378177), a partir de submuestras de
# 100,000 pares de lecturas por corrida, con la misma semilla
# (20261113) y el mismo método de los Módulos 05 y 06.
# Generado por el Módulo 07 de la serie RNA-seq.
# Uso: bash 07_cuantificar_6_muestras.sh
# Requisitos: fastp (conda install -c bioconda fastp) o cutadapt
#   (pip install cutadapt) si fastp no arranca en el equipo;
#   Salmon (conda install -c bioconda salmon, o el binario en
#   salmon-linux-x86_64/bin/salmon) y R con ShortRead
#   (BiocManager::install("ShortRead")) para la submuestra.
#   El ensamblaje Trinity.fasta debe estar en la carpeta de trabajo
#   (es el ensamblaje del Módulo 05) y los FASTQ crudos en fastq/.
#   En Linux, Salmon necesita el locale en_US.UTF-8 generado
#   (sudo localedef -i en_US -f UTF-8 en_US.UTF-8).
# Cada corrida produce una carpeta salmon_<corrida>/ con quant.sf.
# La corrida SRR5314137 (WT_rep2) se reutiliza de la cuantificación
# del Módulo 06. Después, 07_construir_matriz_conteos.R junta los
# seis quant.sf en 07_matriz_conteos_chlorella.csv con tximport.
# La variante con las lecturas completas (sin submuestrear) es el
# guion 06_cuantificar_salmon.sh del Módulo 06.

set -e
export LC_ALL=en_US.UTF-8
cd "$(dirname "$0")"

if command -v fastp >/dev/null 2>&1; then
  FASTP=fastp
elif [ -x fastp ]; then
  FASTP=./fastp
else
  FASTP=""
fi
# fastp necesita la librería libisal.so.2; si no está en el sistema,
# el binario no arranca y se usa cutadapt como alternativa, con los
# mismos criterios (adaptadores TruSeq, calidad 20, longitud mínima
# 36). En un equipo normal, fastp se instala con
# 'conda install -c bioconda fastp' (conda trae libisal).
if [ -n "$FASTP" ] && ! "$FASTP" --version >/dev/null 2>&1; then
  echo "fastp no arranca en este equipo (falta libisal.so.2); se usa cutadapt."
  FASTP=""
fi
if [ -z "$FASTP" ]; then
  if command -v cutadapt >/dev/null 2>&1; then
    CUTADAPT=cutadapt
  elif [ -x cutadapt-venv/bin/cutadapt ]; then
    CUTADAPT=cutadapt-venv/bin/cutadapt
  else
    echo "No se encontró fastp ni cutadapt. Instala uno de los dos:" >&2
    echo "  conda install -c bioconda fastp   (o pip install cutadapt)" >&2
    exit 1
  fi
fi

if command -v salmon >/dev/null 2>&1; then
  SALMON=salmon
elif [ -x salmon-linux-x86_64/bin/salmon ]; then
  SALMON=salmon-linux-x86_64/bin/salmon
else
  echo "No se encontró Salmon. Instálalo con 'conda install -c bioconda salmon'." >&2
  exit 1
fi

if command -v Rscript >/dev/null 2>&1; then
  RSCRIPT=Rscript
elif [ -x Rscript.sh ]; then
  RSCRIPT=./Rscript.sh
else
  echo "No se encontró Rscript. Instala R (https://www.r-project.org/)." >&2
  exit 1
fi

if [ ! -d salmon_index ]; then
  "$SALMON" index -t Trinity.fasta -i salmon_index -k 31
fi

mkdir -p limpieza/fastp submuestras

for corrida in SRR5314136 SRR5314138 SRR5314139 SRR5314140 SRR5314141; do
  # 1. Limpieza con fastp (o cutadapt si fastp no arranca), con los
  #    mismos parámetros del Módulo 04: adaptadores TruSeq, calidad
  #    mínima 20 y longitud mínima 36 nt.
  if [ ! -f "limpieza/fastp/${corrida}_1.clean.fq.gz" ]; then
    if [ -n "$FASTP" ]; then
      "$FASTP" --in1 "fastq/${corrida}_1.fastq.gz" \
               --in2 "fastq/${corrida}_2.fastq.gz" \
               --out1 "limpieza/fastp/${corrida}_1.clean.fq.gz" \
               --out2 "limpieza/fastp/${corrida}_2.clean.fq.gz" \
               --qualified_quality_phred 20 --unqualified_percent_limit 40 \
               --cut_front --cut_tail --cut_window_size 4 \
               --cut_mean_quality 20 --length_required 36 --thread 4 \
               --json "limpieza/fastp/${corrida}.fastp.json" \
               --html "limpieza/fastp/${corrida}.fastp.html"
    else
      mkdir -p limpieza/cutadapt
      "$CUTADAPT" -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
                  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
                  -q 20,20 -m 36 --pair-filter=both -j 2 \
                  --json "limpieza/cutadapt/${corrida}.cutadapt.json" \
                  -o "limpieza/fastp/${corrida}_1.clean.fq.gz" \
                  -p "limpieza/fastp/${corrida}_2.clean.fq.gz" \
                  "fastq/${corrida}_1.fastq.gz" "fastq/${corrida}_2.fastq.gz"
    fi
  fi
  # 2. Submuestra de 100,000 pares con semilla fija (Módulo 05).
  if [ ! -f "submuestras/${corrida}_sub100k_1.fq.gz" ]; then
    "$RSCRIPT" 07_submuestrear.R "$corrida"
  fi
  # 3. Cuantificación con Salmon, con los parámetros del Módulo 06.
  if [ ! -f "salmon_${corrida}/quant.sf" ]; then
    "$SALMON" quant -i salmon_index -l A \
      -1 "submuestras/${corrida}_sub100k_1.fq.gz" \
      -2 "submuestras/${corrida}_sub100k_2.fq.gz" \
      -p 2 --validateMappings --gcBias -o "salmon_${corrida}"
  fi
done

echo "Cuantificación con Salmon terminada: 6 carpetas salmon_SRR* con quant.sf"
echo "Ahora corre: Rscript 07_construir_matriz_conteos.R"
