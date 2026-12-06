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

# Los arreglos guardan el mejor alineamiento encontrado para cada gen y muestra.
declare -A mejor_orf mejor_identidad mejor_cobertura mejor_evalue

# ==============================
# FASE 3. BÚSQUEDA Y RESUMEN POR MUESTRA
# Ejecuta BLASTP, elige un alineamiento por gen y completa los 78 genes del catálogo.
# ==============================

printf 'Fase 3: búsqueda BLASTP y resumen por muestra\n'
for i in "${!nombres_muestra[@]}"; do
  muestra=${nombres_muestra[i]}
  archivo_blast="$carpeta_salida/$muestra/blastp.tsv"
  archivo_resumen="$carpeta_salida/$muestra/resumen_78.tsv"
  mkdir "$carpeta_salida/$muestra"
  printf 'Comparando muestra: %s\n' "$muestra"

  blastp \
    -query "${rutas_orf[i]}/orf.faa" \
    -db "$carpeta_temporal/marcadores" \
    -evalue 1e-5 \
    -max_target_seqs 78 \
    -outfmt '6 qseqid sseqid pident sstart send slen evalue' \
    -out "$archivo_blast"

  # Ordena cada gen por menor E-value y luego mayor identidad.
  # El primer alineamiento de cada gen queda como su candidato más prometedor.
  while IFS=$'\t' read -r orf gen identidad inicio_ref fin_ref largo_ref evalue; do
    clave="$muestra|$gen"
    if [ -z "${mejor_orf[$clave]+x}" ] && [ "$largo_ref" -gt 0 ]; then
      if [ "$fin_ref" -ge "$inicio_ref" ]; then
        aa_alineados=$((fin_ref - inicio_ref + 1))
      else
        aa_alineados=$((inicio_ref - fin_ref + 1))
      fi
      cobertura_num=$(((aa_alineados * 10000 + largo_ref / 2) / largo_ref))
      cobertura=$(printf '%d.%02d' "$((cobertura_num / 100))" "$((cobertura_num % 100))")
      mejor_orf[$clave]=$orf
      mejor_identidad[$clave]=$identidad
      mejor_cobertura[$clave]=$cobertura
      mejor_evalue[$clave]=$evalue
    fi
  done < <(sort -t $'\t' -k2,2 -k7,7g -k3,3nr "$archivo_blast")

  printf 'gen\tsistema\torf\tidentidad_pct\tcobertura_referencia_pct\tevalue\testado\n' > "$archivo_resumen"
  while IFS=
    if [ -n "${mejor_orf[$clave]+x}" ]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\thit\n' \
        "$gen" "$sistema" "${mejor_orf[$clave]}" "${mejor_identidad[$clave]}" \
        "${mejor_cobertura[$clave]}" "${mejor_evalue[$clave]}" >> "$archivo_resumen"
    else
      printf '%s\t%s\tsin_hit\tNA\tNA\tNA\tsin_hit\n' \
        "$gen" "$sistema" >> "$archivo_resumen"
    fi
  done < "$catalogo"
done

# ==============================
# FASE 4. COMPARACIÓN DE IDENTIDAD ENTRE MUESTRAS
# Reúne en una sola tabla la identidad de cada gen frente a la referencia en cada cepa.
# ==============================

printf 'Fase 4: comparación de identidad entre muestras\n'
if [ "${#nombres_muestra[@]}" -lt 2 ]; then
  echo 'Error de comparación: se necesitan al menos dos muestras.'
  echo "Los resultados disponibles se conservaron en: $carpeta_salida"
  exit 1
fi

archivo_comparacion="$carpeta_salida/comparacion_identidad.tsv"
{
  printf 'gen\tsistema'
  for muestra in "${nombres_muestra[@]}"; do
    nombre_cepa=${muestra#resultados_}
    printf '\t%s_identidad_pct' "$nombre_cepa"
  done
  printf '\n'

  while IFS=
    for muestra in "${nombres_muestra[@]}"; do
      clave="$muestra|$gen"
      if [ -n "${mejor_identidad[$clave]+x}" ]; then
        printf '\t%s' "${mejor_identidad[$clave]}"
      else
        printf '\tsin_hit'
      fi
    done
    printf '\n'
  done < "$catalogo"
} > "$archivo_comparacion"

# ==============================
# FASE 5. UBICACIÓN DE RESULTADOS
# Muestra las tablas que se generaron.
# ==============================

printf 'Fase 5: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
  printf '  %s/resumen_78.tsv\n' "$muestra"
done
printf '  comparacion_identidad.tsv\n'
printf 'La comparación reporta identidad de cada cepa frente al catálogo de referencia.\n'
\t' read -r gen sistema refseq secuencia evidencia cds; do
    if [ "$gen" = "gen" ]; then
      continue
    fi
    clave="$muestra|$gen"
    if [ -n "${mejor_orf[$clave]+x}" ]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\thit\n' \
        "$gen" "$sistema" "${mejor_orf[$clave]}" "${mejor_identidad[$clave]}" \
        "${mejor_cobertura[$clave]}" "${mejor_evalue[$clave]}" >> "$archivo_resumen"
    else
      printf '%s\t%s\tsin_hit\tNA\tNA\tNA\tsin_hit\n' \
        "$gen" "$sistema" >> "$archivo_resumen"
    fi
  done < "$catalogo"
done

# ==============================
# FASE 4. COMPARACIÓN DE IDENTIDAD ENTRE MUESTRAS
# Reúne en una sola tabla la identidad de cada gen frente a la referencia en cada cepa.
# ==============================

printf 'Fase 4: comparación de identidad entre muestras\n'
if [ "${#nombres_muestra[@]}" -lt 2 ]; then
  echo 'Error de comparación: se necesitan al menos dos muestras.'
  echo "Los resultados disponibles se conservaron en: $carpeta_salida"
  exit 1
fi

archivo_comparacion="$carpeta_salida/comparacion_identidad.tsv"
{
  printf 'gen\tsistema'
  for muestra in "${nombres_muestra[@]}"; do
    nombre_cepa=${muestra#resultados_}
    printf '\t%s_identidad_pct' "$nombre_cepa"
  done
  printf '\n'

  read -r encabezado_catalogo < "$catalogo"
  while IFS=$'\t' read -r gen sistema refseq secuencia evidencia cds; do
    printf '%s\t%s' "$gen" "$sistema"
    for muestra in "${nombres_muestra[@]}"; do
      clave="$muestra|$gen"
      if [ -n "${mejor_identidad[$clave]+x}" ]; then
        printf '\t%s' "${mejor_identidad[$clave]}"
      else
        printf '\tsin_hit'
      fi
    done
    printf '\n'
  done < "$catalogo"
} > "$archivo_comparacion"

# ==============================
# FASE 5. UBICACIÓN DE RESULTADOS
# Muestra las tablas que se generaron.
# ==============================

printf 'Fase 5: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
  printf '  %s/resumen_78.tsv\n' "$muestra"
done
printf '  comparacion_identidad.tsv\n'
printf 'La comparación reporta identidad de cada cepa frente al catálogo de referencia.\n'
\t' read -r gen sistema refseq secuencia evidencia cds; do
    if [ "$gen" = "gen" ]; then
      continue
    fi
    printf '%s\t%s' "$gen" "$sistema"
    for muestra in "${nombres_muestra[@]}"; do
      clave="$muestra|$gen"
      if [ -n "${mejor_identidad[$clave]+x}" ]; then
        printf '\t%s' "${mejor_identidad[$clave]}"
      else
        printf '\tsin_hit'
      fi
    done
    printf '\n'
  done < "$catalogo"
} > "$archivo_comparacion"

# ==============================
# FASE 5. UBICACIÓN DE RESULTADOS
# Muestra las tablas que se generaron.
# ==============================

printf 'Fase 5: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
  printf '  %s/resumen_78.tsv\n' "$muestra"
done
printf '  comparacion_identidad.tsv\n'
printf 'La comparación reporta identidad de cada cepa frente al catálogo de referencia.\n'
\t' read -r gen sistema refseq secuencia evidencia cds; do
    if [ "$gen" = "gen" ]; then
      continue
    fi
    clave="$muestra|$gen"
    if [ -n "${mejor_orf[$clave]+x}" ]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\thit\n' \
        "$gen" "$sistema" "${mejor_orf[$clave]}" "${mejor_identidad[$clave]}" \
        "${mejor_cobertura[$clave]}" "${mejor_evalue[$clave]}" >> "$archivo_resumen"
    else
      printf '%s\t%s\tsin_hit\tNA\tNA\tNA\tsin_hit\n' \
        "$gen" "$sistema" >> "$archivo_resumen"
    fi
  done < "$catalogo"
done

# ==============================
# FASE 4. COMPARACIÓN DE IDENTIDAD ENTRE MUESTRAS
# Reúne en una sola tabla la identidad de cada gen frente a la referencia en cada cepa.
# ==============================

printf 'Fase 4: comparación de identidad entre muestras\n'
if [ "${#nombres_muestra[@]}" -lt 2 ]; then
  echo 'Error de comparación: se necesitan al menos dos muestras.'
  echo "Los resultados disponibles se conservaron en: $carpeta_salida"
  exit 1
fi

archivo_comparacion="$carpeta_salida/comparacion_identidad.tsv"
{
  printf 'gen\tsistema'
  for muestra in "${nombres_muestra[@]}"; do
    nombre_cepa=${muestra#resultados_}
    printf '\t%s_identidad_pct' "$nombre_cepa"
  done
  printf '\n'

  read -r encabezado_catalogo < "$catalogo"
  while IFS=$'\t' read -r gen sistema refseq secuencia evidencia cds; do
    printf '%s\t%s' "$gen" "$sistema"
    for muestra in "${nombres_muestra[@]}"; do
      clave="$muestra|$gen"
      if [ -n "${mejor_identidad[$clave]+x}" ]; then
        printf '\t%s' "${mejor_identidad[$clave]}"
      else
        printf '\tsin_hit'
      fi
    done
    printf '\n'
  done < "$catalogo"
} > "$archivo_comparacion"

# ==============================
# FASE 5. UBICACIÓN DE RESULTADOS
# Muestra las tablas que se generaron.
# ==============================

printf 'Fase 5: resultados guardados\n'
printf 'Carpeta: %s\n' "$carpeta_salida"
for muestra in "${nombres_muestra[@]}"; do
  printf '  %s/blastp.tsv\n' "$muestra"
  printf '  %s/resumen_78.tsv\n' "$muestra"
done
printf '  comparacion_identidad.tsv\n'
printf 'La comparación reporta identidad de cada cepa frente al catálogo de referencia.\n'
