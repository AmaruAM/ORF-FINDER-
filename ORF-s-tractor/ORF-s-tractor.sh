#!/bin/bash
# ORF-s-tractor: validación FASTA, extracción de ORF y traducción a proteínas.

read -e -p 'Ruta absoluta de un archivo .fna o carpeta con archivos .fna: ' ruta_entrada
read -e -p 'Ruta absoluta de la carpeta donde guardar los resultados: ' carpeta_salida

if [ -z "$ruta_entrada" ] || [ -z "$carpeta_salida" ]; then
  echo 'Debes indicar la entrada y la carpeta de salida.'
  exit 1
fi
if [ "${ruta_entrada:0:1}" != "/" ] || [ "${carpeta_salida:0:1}" != "/" ]; then
  echo 'Debes escribir ambas rutas completas, comenzando con /.'
  exit 1
fi

archivos_fna=()
if [ -f "$ruta_entrada" ]; then
  if [ "${ruta_entrada##*.}" != "fna" ]; then
    echo 'El archivo debe terminar en .fna.'
    exit 1
  fi
  archivos_fna=("$ruta_entrada")
elif [ -d "$ruta_entrada" ]; then
  for archivo in "$ruta_entrada"/*.fna; do
    if [ -f "$archivo" ]; then archivos_fna+=("$archivo"); fi
  done
else
  echo 'La ruta no es un archivo .fna ni una carpeta.'
  exit 1
fi
if [ "${#archivos_fna[@]}" -eq 0 ]; then
  echo 'No se encontraron archivos .fna.'
  exit 1
fi
mkdir -p "$carpeta_salida"


for archivo_fna in "${archivos_fna[@]}"; do
  nombre_muestra=${archivo_fna##*/}
  nombre_muestra=${nombre_muestra%.fna}
  carpeta_resultados="$carpeta_salida/resultados_$nombre_muestra"
  if ! mkdir "$carpeta_resultados"; then
    echo "No se pudo crear '$carpeta_resultados'. Si ya existe, selecciona otro nombre o carpeta de salida."
    exit 1
  fi
  cd "$carpeta_resultados"

# ==============================
# FASE 1. VALIDACIÓN DEL ARCHIVO
# Comprueba que el .fna tenga un registro y una secuencia válida.
# ==============================

printf 'Fase 1: validación del archivo\n'

cantidad_encabezados=$(grep -c '^>' "$archivo_fna")
if [ "$cantidad_encabezados" -ne 1 ]; then
  echo 'Para esta prueba, cada .fna debe tener un solo registro FASTA.'
  exit 1
fi

encabezado_fasta=$(grep '^>' "$archivo_fna" | head -n 1)
contig=${encabezado_fasta#>}
contig=${contig%% *}
secuencia_genoma=$(grep -v '^>' "$archivo_fna" | tr -d '[:space:]' | tr 'a-z' 'A-Z')
if [ -z "$secuencia_genoma" ]; then
  echo 'La secuencia FASTA está vacía.'
  exit 1
fi
if echo "$secuencia_genoma" | grep -q -E '[^ACGT]'; then
  echo 'La secuencia debe contener únicamente A, C, G y T para esta prueba.'
  exit 1
fi

# ==============================
# FASE 2. EXTRACCIÓN DE ORF
# Recorre seis marcos y guarda un ORF principal por cada codón STOP.
# ==============================

printf 'Fase 2: extracción de ORF\n'
mkdir 01_orf
secuencia_inversa=$(echo "$secuencia_genoma" | tr 'ACGT' 'TGCA' | rev)

printf '%s\n%s\n' "$secuencia_genoma" "$secuencia_inversa" | awk -v contig="$contig" '
BEGIN {
  OFS="\t"
  archivo_fna="01_orf/orf.fna"
  archivo_tsv="01_orf/orf.tsv"
  print "contig", "inicio", "fin", "hebra", "id", "longitud_pb" > archivo_tsv
  printf "" > archivo_fna
}
{
  secuencia=$0
  longitud=length(secuencia)
  if (NR==1) hebra="+"
  else hebra="-"

  for (marco=0; marco<3; marco++) {
    primer_inicio=0
    for (posicion=marco+1; posicion+2<=longitud; posicion+=3) {
      codon=substr(secuencia, posicion, 3)

      if (codon=="ATG" || codon=="GTG" || codon=="TTG") {
        if (primer_inicio==0) primer_inicio=posicion
      }

      if (codon=="TAA" || codon=="TAG" || codon=="TGA") {
        if (primer_inicio>0) {
          longitud_orf=posicion-primer_inicio+3
          if (longitud_orf>=258) {
            if (hebra=="+") {
              inicio_genoma=primer_inicio
              fin_genoma=posicion+2
            } else {
              inicio_genoma=longitud-posicion-1
              fin_genoma=longitud-primer_inicio+1
            }

            cantidad_orf++
            id_orf="ORF_" cantidad_orf
            secuencia_orf=substr(secuencia, primer_inicio, longitud_orf)
            print ">" id_orf " " contig ":" inicio_genoma "-" fin_genoma "(" hebra ")" > archivo_fna
            for (inicio_linea=1; inicio_linea<=longitud_orf; inicio_linea+=80) {
              print substr(secuencia_orf, inicio_linea, 80) > archivo_fna
            }
            print contig, inicio_genoma, fin_genoma, hebra, id_orf, longitud_orf > archivo_tsv
          }
        }
        primer_inicio=0
      }
    }
  }
}
END {
  print "contigs\t1"
  print "orf_candidatos\t" cantidad_orf+0
}' > resumen.tsv


# ==============================
# FASE 3. TRADUCCIÓN A PROTEÍNAS
# Lee el ADN de cada ORF y guarda su secuencia de aminoácidos.
# ==============================

printf 'Fase 3: traducción a proteínas\n'
awk '
BEGIN {
  RS=">"
  bases="TCAG"
  amino="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
  for (i=1; i<=4; i++) {
    for (j=1; j<=4; j++) {
      for (k=1; k<=4; k++) {
        codigos[substr(bases,i,1) substr(bases,j,1) substr(bases,k,1)]=substr(amino,++n,1)
      }
    }
  }
  archivo_faa="01_orf/orf.faa"
  printf "" > archivo_faa
}
NR>1 {
  cantidad_lineas=split($0, lineas, "\n")
  encabezado=lineas[1]
  secuencia=""
  for (i=2; i<=cantidad_lineas; i++) secuencia=secuencia lineas[i]
  gsub(/[[:space:]]/, "", secuencia)

  proteina=""
  for (posicion=1; posicion+2<=length(secuencia); posicion+=3) {
    codon=substr(secuencia, posicion, 3)
    if (!(codon in codigos) || codigos[codon]=="*") break
    proteina=proteina codigos[codon]
  }

  codon_inicial=substr(secuencia,1,3)
  if (codon_inicial=="ATG" || codon_inicial=="GTG" || codon_inicial=="TTG") {
    proteina="M" substr(proteina,2)
  }

  if (length(proteina)>0) {
    print ">" encabezado >> archivo_faa
    for (inicio=1; inicio<=length(proteina); inicio+=60) {
      print substr(proteina,inicio,60) >> archivo_faa
    }
  }
}' 01_orf/orf.fna

printf '%s\n' "$archivo_fna" > origen.txt
  cd "$carpeta_salida"
done

