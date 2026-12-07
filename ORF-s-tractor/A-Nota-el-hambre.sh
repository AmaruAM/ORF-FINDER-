#!/bin/bash
# A-Nota-el-hambre: comparación de ORF traducidos contra un catálogo de proteínas.

# ==============================
# FASE 1. ENTRADA Y MUESTRAS
# Solicita la carpeta de corrida y el catálogo de referencia.
# ==============================

printf 'Fase 1: entrada y muestras\n'
read -p 'Ruta absoluta de la carpeta de corrida de ORF-s-tractor: ' ruta_corrida
read -p 'Ruta absoluta de marcadores.tsv: ' catalogo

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
# FASE 2. PREPARACIÓN DE REFERENCIAS
# Forma la base local temporal que BLASTP necesita para comparar proteínas.
# ==============================

printf 'Fase 2: preparación de referencias\n'
carpeta_salida="$ruta_corrida/A-Nota-el-hambre"
if ! mkdir "$carpeta_salida"; then
  echo "No se pudo crear $carpeta_salida. Revisa si ya existe."
  exit 1
fi

carpeta_temporal="$carpeta_salida/temporales"
mkdir "$carpeta_temporal" || exit 1
awk -F '\t' 'NR > 1 && $1 != "" {print ">" $1; print $4}' "$catalogo" > "$carpeta_temporal/referencias.faa"
awk -F '\t' 'NR > 1 && $1 != "" {print $1}' "$catalogo" > "$carpeta_temporal/genes.txt"

if ! makeblastdb -in "$carpeta_temporal/referencias.faa" -dbtype prot -out "$carpeta_temporal/marcadores"; then
  rm -r "$carpeta_temporal"
  exit 1
fi

# ==============================
# FASE 3. BÚSQUEDA Y RESUMEN POR MUESTRA
# Ordena los hits y guarda identidad y cobertura del primero de cada gen.
# ==============================

printf 'Fase 3: búsqueda y resumen por muestra\n'
columnas_cepas=()
for i in "${!nombres_muestra[@]}"; do
  muestra=${nombres_muestra[i]}
  carpeta_muestra="$carpeta_salida/$muestra"
  archivo_blast="$carpeta_muestra/blastp.tsv"
  archivo_resumen="$carpeta_muestra/resumen_78.tsv"
  archivo_ordenado="$carpeta_temporal/blast_ordenado.tsv"
  mkdir "$carpeta_muestra" || exit 1
  printf 'Comparando muestra: %s\n' "$muestra"

  if ! blastp \
    -query "${rutas_orf[i]}/orf.faa" \
    -db "$carpeta_temporal/marcadores" \
    -evalue 1e-5 \
    -max_target_seqs 78 \
    -outfmt '6 qseqid sseqid pident sstart send slen evalue' \
    -out "$archivo_blast"; then
    rm -r "$carpeta_temporal"
    exit 1
  fi

  # Ordena filas completas por gen, menor E-value y mayor identidad.
  sort -t $'\t' -k2,2 -k7,7g -k3,3nr "$archivo_blast" > "$archivo_ordenado" || exit 1

  printf 'gen\tidentidad_pct\tcobertura_referencia_pct\n' > "$archivo_resumen"
  # Los IDs del catálogo son palabras sin espacios. Se mantiene su orden.
  for gen in $(cat "$carpeta_temporal/genes.txt"); do
    datos=$(awk -F '\t' -v gen="$gen" '
      $2 == gen && $6 > 0 {
        cobertura = 100 * ($5 - $4 + 1) / $6
        printf "%s\t%.2f\n", $3, cobertura
        exit
      }
    ' "$archivo_ordenado") || exit 1
    if [ -z "$datos" ]; then
      datos=$'sin_hit\tsin_hit'
    fi
    printf '%s\t%s\n' "$gen" "$datos" >> "$archivo_resumen"
  done

  # Extrae las dos columnas de la muestra para unirlas después con paste.
  nombre_cepa=$(echo "$muestra" | sed 's/^resultados_//')
  archivo_columnas="$carpeta_temporal/cepa_$i.tsv"
  printf '%s_identidad_pct\t%s_cobertura_referencia_pct\n' "$nombre_cepa" "$nombre_cepa" > "$archivo_columnas"
  cut -f2,3 "$archivo_resumen" | sed '1d' >> "$archivo_columnas"
  columnas_cepas+=("$archivo_columnas")
done

# ==============================
# FASE 4. COMPARACIÓN ENTRE MUESTRAS
# Une las tablas fila por fila: los resúmenes siguen el orden del catálogo.
# ==============================

printf 'Fase 4: comparación entre muestras\n'
if [ "${#nombres_muestra[@]}" -lt 2 ]; then
  rm -r "$carpeta_temporal"
  echo 'Error de comparación: se necesitan al menos dos muestras.'
  echo "Los resúmenes disponibles se conservaron en: $carpeta_salida"
  exit 1
fi

cut -f1 "$archivo_resumen" > "$carpeta_temporal/columna_gen.tsv"
if ! paste "$carpeta_temporal/columna_gen.tsv" "${columnas_cepas[@]}" > "$carpeta_salida/comparacion_identidad.tsv"; then
  rm -r "$carpeta_temporal"
  exit 1
fi
rm -r "$carpeta_temporal" || exit 1

# ==============================
# FASE 5. UBICACIÓN DE RESULTADOS
# Indica dónde se guardaron los archivos.
# ==============================

printf 'Fase 5: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
  printf '  %s/resumen_78.tsv\n' "$muestra"
done
printf '  comparacion_identidad.tsv\n'
