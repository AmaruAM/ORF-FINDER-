#!/bin/bash
# A-Nota-el-hambre: búsqueda local de proteínas ORF contra referencias de starvation.

# ==============================
# FASE 1. ENTRADA Y MUESTRAS
# Solicita la corrida de ORF-s-tractor y el catálogo de proteínas.
# ==============================

printf 'Fase 1: entrada y muestras\n'
read -e -p 'Ruta absoluta de la carpeta de corrida de ORF-s-tractor: ' ruta_corrida
read -e -p 'Ruta absoluta de marcadores.tsv: ' catalogo

if [ -z "$ruta_corrida" ] || [ "${ruta_corrida:0:1}" != "/" ] || [ ! -d "$ruta_corrida" ]; then
  echo 'La ruta de corrida debe ser una carpeta absoluta existente.'
  exit 1
fi
if [ -z "$catalogo" ] || [ "${catalogo:0:1}" != "/" ] || [ ! -f "$catalogo" ]; then
  echo 'No se encontró marcadores.tsv en esa ruta absoluta.'
  exit 1
fi

nombres_muestra=()
rutas_orf=()
for carpeta_muestra in "$ruta_corrida"/*; do
  if [ -f "$carpeta_muestra/origen.txt" ] && [ -f "$carpeta_muestra/01_orf/orf.faa" ]; then
    nombres_muestra+=("$(basename "$carpeta_muestra")")
    rutas_orf+=("$carpeta_muestra/01_orf")
  fi
done

if [ "${#nombres_muestra[@]}" -eq 0 ]; then
  echo 'No se encontraron muestras con 01_orf/orf.faa.'
  exit 1
fi
printf 'Muestras encontradas: %s\n' "${#nombres_muestra[@]}"

# ==============================
# FASE 2. BASE LOCAL DE REFERENCIA
# Convierte las proteínas del catálogo FASTA y las prepara para BLASTP.
# ==============================

printf 'Fase 2: preparación de la base local de proteínas\n'
if ! command -v makeblastdb >/dev/null || ! command -v blastp >/dev/null; then
  echo 'No se encontraron makeblastdb y blastp.'
  echo 'Instala BLAST+: sudo apt-get update && sudo apt-get install -y ncbi-blast+'
  exit 1
fi

carpeta_salida="$ruta_corrida/A-Nota-el-hambre"
if [ -e "$carpeta_salida" ]; then
  echo "Ya existe la carpeta: $carpeta_salida"
  echo 'Elige otra corrida para no sobrescribir los resultados.'
  exit 1
fi
mkdir "$carpeta_salida"

carpeta_temporal=$(mktemp -d)
trap 'rm -rf "$carpeta_temporal"' EXIT
awk -F '\t' 'NR>1 {print ">" $1; print $4}' "$catalogo" > "$carpeta_temporal/referencias.faa"
makeblastdb -in "$carpeta_temporal/referencias.faa" -dbtype prot -out "$carpeta_temporal/marcadores"

# ==============================
# FASE 3. BÚSQUEDA BLASTP POR MUESTRA
# Compara cada ORF traducido contra la misma base local y guarda el resultado crudo.
# ==============================

printf 'Fase 3: búsqueda BLASTP por muestra\n'
for i in "${!nombres_muestra[@]}"; do
  muestra=${nombres_muestra[i]}
  mkdir "$carpeta_salida/$muestra"
  printf 'Comparando muestra: %s\n' "$muestra"
  blastp \
    -query "${rutas_orf[i]}/orf.faa" \
    -db "$carpeta_temporal/marcadores" \
    -evalue 1e-5 \
    -outfmt '7 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp' \
    -out "$carpeta_salida/$muestra/blastp.tsv"
done

# ==============================
# FASE 4. UBICACIÓN DEL RESULTADO
# Indica las tablas crudas que se revisarán antes de definir filtros.
# ==============================

printf 'Fase 4: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
done
printf 'Cada blastp.tsv conserva la salida tabular de BLASTP, incluidos los comentarios y consultas sin coincidencias.\n'
