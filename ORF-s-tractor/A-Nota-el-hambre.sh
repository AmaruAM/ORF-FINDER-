#!/bin/bash
# A-Nota-el-hambre: comparación de ORF traducidos contra un catálogo de proteínas.

# ==============================
# FASE 1. ENTRADA Y MUESTRAS
# Solicita la carpeta de corrida y el catálogo de referencia.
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
# FASE 2. PREPARACIÓN DE REFERENCIAS
# Forma la base local temporal que BLASTP necesita para comparar proteínas.
# ==============================

printf 'Fase 2: preparación de referencias\n'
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

declare -A mejor_identidad mejor_cobertura

# ==============================
# FASE 3. BÚSQUEDA Y RESUMEN POR MUESTRA
# Ejecuta BLASTP y guarda la identidad del mejor alineamiento por gen.
# ==============================

printf 'Fase 3: búsqueda y resumen por muestra\n'
for i in "${!nombres_muestra[@]}"; do
  muestra=${nombres_muestra[i]}
  carpeta_muestra="$carpeta_salida/$muestra"
  archivo_blast="$carpeta_muestra/blastp.tsv"
  archivo_resumen="$carpeta_muestra/resumen_78.tsv"
  mkdir "$carpeta_muestra"
  printf 'Comparando muestra: %s\n' "$muestra"

  blastp \
    -query "${rutas_orf[i]}/orf.faa" \
    -db "$carpeta_temporal/marcadores" \
    -evalue 1e-5 \
    -max_target_seqs 78 \
    -outfmt '6 qseqid sseqid pident sstart send slen evalue' \
    -out "$archivo_blast"

  # Ordena por gen, menor E-value y mayor identidad.
  # Conserva identidad y cobertura del primer alineamiento para cada gen.
  while IFS=$'\t' read -r orf gen identidad inicio_ref fin_ref largo_ref evalue; do
    clave="$muestra|$gen"
    if [ -z "${mejor_identidad[$clave]+x}" ] && [ "$largo_ref" -gt 0 ]; then
      if [ "$fin_ref" -ge "$inicio_ref" ]; then
        aa_alineados=$((fin_ref - inicio_ref + 1))
      else
        aa_alineados=$((inicio_ref - fin_ref + 1))
      fi
      cobertura_num=$(((aa_alineados * 10000 + largo_ref / 2) / largo_ref))
      cobertura=$(printf '%d.%02d' "$((cobertura_num / 100))" "$((cobertura_num % 100))")
      mejor_identidad[$clave]=$identidad
      mejor_cobertura[$clave]=$cobertura
    fi
  done < <(sort -t $'\t' -k2,2 -k7,7g -k3,3nr "$archivo_blast")
  printf 'gen\tidentidad_pct\tcobertura_referencia_pct\n' > "$archivo_resumen"
  while IFS=$'\t' read -r gen resto; do
    if [ "$gen" = "gen" ]; then
      continue
    fi
    clave="$muestra|$gen"
    if [ -n "${mejor_identidad[$clave]+x}" ]; then
      printf '%s\t%s\t%s\n' "$gen" "${mejor_identidad[$clave]}" "${mejor_cobertura[$clave]}" >> "$archivo_resumen"
    else
      printf '%s\tsin_hit\tsin_hit\n' "$gen" >> "$archivo_resumen"
    fi
  done < "$catalogo"
done

# ==============================
# FASE 4. COMPARACIÓN ENTRE MUESTRAS
# Pone lado a lado la identidad de cada gen en las cepas ingresadas.
# ==============================

printf 'Fase 4: comparación entre muestras\n'
if [ "${#nombres_muestra[@]}" -lt 2 ]; then
  echo 'Error de comparación: se necesitan al menos dos muestras.'
  echo "Los resúmenes disponibles se conservaron en: $carpeta_salida"
  exit 1
fi

archivo_comparacion="$carpeta_salida/comparacion_identidad.tsv"
{
  printf 'gen'
  for muestra in "${nombres_muestra[@]}"; do
    nombre_cepa=${muestra#resultados_}
    printf '\t%s_identidad_pct\t%s_cobertura_referencia_pct' "$nombre_cepa" "$nombre_cepa"
  done
  printf '\n'

  while IFS=$'\t' read -r gen resto; do
    if [ "$gen" = "gen" ]; then
      continue
    fi
    printf '%s' "$gen"
    for muestra in "${nombres_muestra[@]}"; do
      clave="$muestra|$gen"
      if [ -n "${mejor_identidad[$clave]+x}" ]; then
        printf '\t%s\t%s' "${mejor_identidad[$clave]}" "${mejor_cobertura[$clave]}"
      else
        printf '\tsin_hit\tsin_hit'
      fi
    done
    printf '\n'
  done < "$catalogo"
} > "$archivo_comparacion"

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
