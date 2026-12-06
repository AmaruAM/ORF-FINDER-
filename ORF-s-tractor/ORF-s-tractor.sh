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
# Recorre seis marcos, guarda los ORF y sus coordenadas.
# ==============================

printf 'Fase 2: extracción de ORF\n'
mkdir 01_orf
secuencia_inversa=$(echo "$secuencia_genoma" | tr 'ACGT' 'TGCA' | rev)
longitud_genoma=${#secuencia_genoma}
cantidad_orf=0

printf 'contig\tinicio\tfin\thebra\tid\tlongitud_pb\n' > 01_orf/orf.tsv
printf '' > 01_orf/orf.fna

for strand in + -; do
  if [ "$strand" = "+" ]; then
    secuencia_hebra=$secuencia_genoma
  else
    secuencia_hebra=$secuencia_inversa
  fi

  for frame in 0 1 2; do
    secuencia_marco=${secuencia_hebra:frame}
    archivo_candidatos="candidatos_tmp.tsv"

    echo "$secuencia_marco" | fold -w 3 | grep -n -E '^(ATG|GTG|TTG|TAA|TAG|TGA)$' | awk -F ':' -v strand="$strand" -v frame="$frame" -v longitud_genoma="$longitud_genoma" '
      $2 ~ /^(ATG|GTG|TTG)$/ { starts[++n]=$1 }
      $2 ~ /^(TAA|TAG|TGA)$/ {
        for (i=1; i<=n; i++) {
          longitud_orf=($1-starts[i]+1)*3
          if (longitud_orf>=258) {
            a=frame+(starts[i]-1)*3+1
            b=frame+$1*3
            if (strand=="-") {
              inicio_genoma=longitud_genoma-b+1
              fin_genoma=longitud_genoma-a+1
            } else {
              inicio_genoma=a
              fin_genoma=b
            }
            print inicio_genoma,fin_genoma,strand,longitud_orf
          }
        }
        n=0
      }
    ' > "$archivo_candidatos"

    while read inicio_orf fin_orf hebra_orf longitud_orf; do
      cantidad_orf=$((cantidad_orf+1))
      id_orf=$(printf 'ORF_%07d' "$cantidad_orf")
      if [ "$hebra_orf" = "+" ]; then
        secuencia_orf=${secuencia_genoma:inicio_orf-1:longitud_orf}
      else
        secuencia_orf=${secuencia_inversa:inicio_orf-1:longitud_orf}
      fi
      printf '>%s %s:%s-%s(%s)\n' "$id_orf" "$contig" "$inicio_orf" "$fin_orf" "$hebra_orf" >> 01_orf/orf.fna
      for ((posicion=0; posicion<${#secuencia_orf}; posicion+=80)); do
        printf '%s\n' "${secuencia_orf:posicion:80}" >> 01_orf/orf.fna
      done
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$contig" "$inicio_orf" "$fin_orf" "$hebra_orf" "$id_orf" "$longitud_orf" >> 01_orf/orf.tsv
    done < "$archivo_candidatos"
  done
done
rm candidatos_tmp.tsv

printf 'contigs\t1\norf_candidatos\t%s\n' "$cantidad_orf" > resumen.tsv

# ==============================
# FASE 3. TRADUCCIÓN A PROTEÍNAS
# Lee el ADN de cada ORF y guarda su secuencia de aminoácidos.
# ==============================

printf 'Fase 3: traducción a proteínas\n'
traducir_orf() {
  secuencia_proteina=
  codon_inicial=${secuencia_orf:0:3}
  longitud_secuencia_orf=${#secuencia_orf}
  for ((posicion=0; posicion+2<longitud_secuencia_orf; posicion+=3)); do
    codon=${secuencia_orf:posicion:3}
    if [ "$codon" = TTT ] || [ "$codon" = TTC ]; then aminoacido=F
    elif [ "$codon" = TTA ] || [ "$codon" = TTG ] || [ "$codon" = CTT ] || [ "$codon" = CTC ] || [ "$codon" = CTA ] || [ "$codon" = CTG ]; then aminoacido=L
    elif [ "$codon" = TCT ] || [ "$codon" = TCC ] || [ "$codon" = TCA ] || [ "$codon" = TCG ] || [ "$codon" = AGT ] || [ "$codon" = AGC ]; then aminoacido=S
    elif [ "$codon" = TAT ] || [ "$codon" = TAC ]; then aminoacido=Y
    elif [ "$codon" = TAA ] || [ "$codon" = TAG ] || [ "$codon" = TGA ]; then break
    elif [ "$codon" = TGT ] || [ "$codon" = TGC ]; then aminoacido=C
    elif [ "$codon" = TGG ]; then aminoacido=W
    elif [ "$codon" = CCT ] || [ "$codon" = CCC ] || [ "$codon" = CCA ] || [ "$codon" = CCG ]; then aminoacido=P
    elif [ "$codon" = CAT ] || [ "$codon" = CAC ]; then aminoacido=H
    elif [ "$codon" = CAA ] || [ "$codon" = CAG ]; then aminoacido=Q
    elif [ "$codon" = CGT ] || [ "$codon" = CGC ] || [ "$codon" = CGA ] || [ "$codon" = CGG ] || [ "$codon" = AGA ] || [ "$codon" = AGG ]; then aminoacido=R
    elif [ "$codon" = ATT ] || [ "$codon" = ATC ] || [ "$codon" = ATA ]; then aminoacido=I
    elif [ "$codon" = ATG ]; then aminoacido=M
    elif [ "$codon" = ACT ] || [ "$codon" = ACC ] || [ "$codon" = ACA ] || [ "$codon" = ACG ]; then aminoacido=T
    elif [ "$codon" = AAT ] || [ "$codon" = AAC ]; then aminoacido=N
    elif [ "$codon" = AAA ] || [ "$codon" = AAG ]; then aminoacido=K
    elif [ "$codon" = GTT ] || [ "$codon" = GTC ] || [ "$codon" = GTA ] || [ "$codon" = GTG ]; then aminoacido=V
    elif [ "$codon" = GCT ] || [ "$codon" = GCC ] || [ "$codon" = GCA ] || [ "$codon" = GCG ]; then aminoacido=A
    elif [ "$codon" = GAT ] || [ "$codon" = GAC ]; then aminoacido=D
    elif [ "$codon" = GAA ] || [ "$codon" = GAG ]; then aminoacido=E
    elif [ "$codon" = GGT ] || [ "$codon" = GGC ] || [ "$codon" = GGA ] || [ "$codon" = GGG ]; then aminoacido=G
    else break
    fi
    secuencia_proteina=$secuencia_proteina$aminoacido
  done
  if [ "$codon_inicial" = ATG ] || [ "$codon_inicial" = GTG ] || [ "$codon_inicial" = TTG ]; then
    secuencia_proteina="M${secuencia_proteina:1}"
  fi
  if [ -n "$secuencia_proteina" ]; then
    printf '>%s\n' "$encabezado_orf" >> 01_orf/orf.faa
    for ((posicion=0; posicion<${#secuencia_proteina}; posicion+=60)); do
      printf '%s\n' "${secuencia_proteina:posicion:60}" >> 01_orf/orf.faa
    done
  fi
}
printf '' > 01_orf/orf.faa
encabezado_orf=
secuencia_orf=
while read line; do
  if [ "${line:0:1}" = '>' ]; then
    if [ -n "$encabezado_orf" ]; then traducir_orf; fi
    encabezado_orf=${line:1}
    secuencia_orf=
  else
    secuencia_orf=$secuencia_orf$line
  fi
done < 01_orf/orf.fna
if [ -n "$encabezado_orf" ]; then traducir_orf; fi

printf '%s\n' "$archivo_fna" > origen.txt
  cd "$carpeta_salida"
done

