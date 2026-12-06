#!/bin/bash
# ORF-s-tractor: extracción de ORF, posibles operones y proteínas.

echo 'ORF-s-tractor'
read -e -p 'Ruta absoluta de un archivo .fna o carpeta con archivos .fna: ' input_path
read -e -p 'Ruta absoluta de la carpeta donde guardar los resultados: ' output

if [ -z "$input_path" ] || [ -z "$output" ]; then
  echo 'Debes indicar la entrada y la carpeta de salida.' >&2
  exit 1
fi
if [ "${input_path:0:1}" != "/" ] || [ "${output:0:1}" != "/" ]; then
  echo 'Debes escribir ambas rutas completas, comenzando con /.' >&2
  exit 1
fi

files=()
if [ -f "$input_path" ]; then
  if [ "${input_path##*.}" != "fna" ]; then
    echo 'El archivo debe terminar en .fna.' >&2
    exit 1
  fi
  files=("$input_path")
elif [ -d "$input_path" ]; then
  for file in "$input_path"/*.fna; do
    if [ -f "$file" ]; then files+=("$file"); fi
  done
else
  echo 'La ruta no es un archivo .fna ni una carpeta.' >&2
  exit 1
fi
if [ "${#files[@]}" -eq 0 ]; then
  echo 'No se encontraron archivos .fna.' >&2
  exit 1
fi
mkdir -p "$output"
printf 'Muestras: %s\nResultados en: %s\n' "${#files[@]}" "$output"

for input in "${files[@]}"; do
  name=${input##*/}
  name=${name%.fna}
  run="$output/resultados_$name"
  if ! mkdir "$run"; then
    echo "No se pudo crear '$run'. Si ya existe, selecciona otro nombre o carpeta de salida." >&2
    exit 1
  fi
  cd "$run"

# ==============================
# FASE 1. EXTRACCIÓN DE ORF
# Lee un registro FASTA y guarda secuencias, coordenadas y datos de cada ORF.
# ==============================

mkdir 01_orf
printf '[1/3] Buscando ORF en %s...\n' "$(basename -- "$input")"

header_count=$(grep -c '^>' "$input")
if [ "$header_count" -ne 1 ]; then
  echo 'Para esta prueba, cada .fna debe tener un solo registro FASTA.' >&2
  exit 1
fi

header=$(grep '^>' "$input" | head -n 1)
contig=${header#>}
contig=${contig%% *}
sequence=$(grep -v '^>' "$input" | tr -d '[:space:]' | tr 'a-z' 'A-Z')
if [ -z "$sequence" ]; then
  echo 'La secuencia FASTA está vacía.' >&2
  exit 1
fi
if echo "$sequence" | grep -q -E '[^ACGT]'; then
  echo 'La secuencia debe contener únicamente A, C, G y T para esta prueba.' >&2
  exit 1
fi

reverse_sequence=$(echo "$sequence" | tr 'ACGT' 'TGCA' | rev)
sequence_length=${#sequence}
orf_count=0

printf 'contig\tinicio\tfin\thebra\tid\tlongitud_pb\n' > 01_orf/orf.tsv
printf '' > 01_orf/orf.fna

for strand in + -; do
  if [ "$strand" = "+" ]; then
    oriented_sequence=$sequence
  else
    oriented_sequence=$reverse_sequence
  fi

  for frame in 0 1 2; do
    framed_sequence=${oriented_sequence:frame}
    candidates="candidatos_tmp.tsv"

    echo "$framed_sequence" | fold -w 3 | grep -n -E '^(ATG|GTG|TTG|TAA|TAG|TGA)$' | awk -F ':' -v strand="$strand" -v frame="$frame" -v seq_len="$sequence_length" '
      $2 ~ /^(ATG|GTG|TTG)$/ { starts[++n]=$1 }
      $2 ~ /^(TAA|TAG|TGA)$/ {
        for (i=1; i<=n; i++) {
          size=($1-starts[i]+1)*3
          if (size>=258) {
            a=frame+(starts[i]-1)*3+1
            b=frame+$1*3
            if (strand=="-") {
              left=seq_len-b+1
              right=seq_len-a+1
            } else {
              left=a
              right=b
            }
            print left,right,strand,size
          }
        }
        n=0
      }
    ' > "$candidates"

    while read start end direction size; do
      orf_count=$((orf_count+1))
      id=$(printf 'ORF_%07d' "$orf_count")
      if [ "$direction" = "+" ]; then
        orf_sequence=${sequence:start-1:size}
      else
        orf_sequence=${reverse_sequence:start-1:size}
      fi
      printf '>%s %s:%s-%s(%s)\n' "$id" "$contig" "$start" "$end" "$direction" >> 01_orf/orf.fna
      for ((position=0; position<${#orf_sequence}; position+=80)); do
        printf '%s\n' "${orf_sequence:position:80}" >> 01_orf/orf.fna
      done
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$contig" "$start" "$end" "$direction" "$id" "$size" >> 01_orf/orf.tsv
    done < "$candidates"
  done
done
rm candidatos_tmp.tsv

printf 'contigs\t1\norf_candidatos\t%s\n' "$orf_count" > resumen.tsv
printf 'ORF candidatos: %s. ADN guardado.\n' "$orf_count"

# ==============================
# FASE 2. AGRUPACIÓN DE POSIBLES OPERONES
# Ordena los ORF y agrupa vecinos del mismo contig y hebra separados por 4–75 pb.
# ==============================

printf '[2/3] Agrupando ORF vecinos del mismo contig y hebra...\n'
mkdir 02_operones
tail -n +2 01_orf/orf.tsv | sort -k1,1 -k4,4 -k2,2n -k3,3nr | awk -F '\t' '
BEGIN {
  OFS="\t"
  print "grupo","contig","hebra","orf_1","orf_2","distancia_pb"
}
NR==1 {
  anterior_contig=$1; anterior_hebra=$4; anterior_fin=$3; anterior_orf=$5
}
NR>1 {
  if($1!=anterior_contig || $4!=anterior_hebra) {
    en_grupo=0
    anterior_contig=$1; anterior_hebra=$4; anterior_fin=$3; anterior_orf=$5
  } else if($2>anterior_fin) {
    distancia=$2-anterior_fin-1
    if(distancia>=4 && distancia<=75) {
      if(!en_grupo) grupo++
      print grupo,anterior_contig,anterior_hebra,anterior_orf,$5,distancia
      en_grupo=1
    } else {
      en_grupo=0
    }
    anterior_fin=$3; anterior_orf=$5
  }
}' > 02_operones/posibles_operones.tsv
operones=$(awk -F '\t' 'NR>1 && $1!=anterior {n++; anterior=$1} END {print n+0}' 02_operones/posibles_operones.tsv)
printf 'posibles_operones\t%s\n' "$operones" >> resumen.tsv
printf 'Posibles operones: %s\n' "$operones"

# ==============================
# FASE 3. TRADUCCIÓN A PROTEÍNAS
# Lee el ADN de cada ORF y guarda su secuencia de aminoácidos.
# ==============================

printf '[3/3] Traduciendo ORF a proteína...\n'
translate_orf() {
  protein=
  initial_codon=${sequence:0:3}
  sequence_length=${#sequence}
  for ((position=0; position+2<sequence_length; position+=3)); do
    codon=${sequence:position:3}
    if [[ $codon == TTT || $codon == TTC ]]; then amino=F
    elif [[ $codon == TTA || $codon == TTG || $codon == CTT || $codon == CTC || $codon == CTA || $codon == CTG ]]; then amino=L
    elif [[ $codon == TCT || $codon == TCC || $codon == TCA || $codon == TCG || $codon == AGT || $codon == AGC ]]; then amino=S
    elif [[ $codon == TAT || $codon == TAC ]]; then amino=Y
    elif [[ $codon == TAA || $codon == TAG || $codon == TGA ]]; then break
    elif [[ $codon == TGT || $codon == TGC ]]; then amino=C
    elif [[ $codon == TGG ]]; then amino=W
    elif [[ $codon == CCT || $codon == CCC || $codon == CCA || $codon == CCG ]]; then amino=P
    elif [[ $codon == CAT || $codon == CAC ]]; then amino=H
    elif [[ $codon == CAA || $codon == CAG ]]; then amino=Q
    elif [[ $codon == CGT || $codon == CGC || $codon == CGA || $codon == CGG || $codon == AGA || $codon == AGG ]]; then amino=R
    elif [[ $codon == ATT || $codon == ATC || $codon == ATA ]]; then amino=I
    elif [[ $codon == ATG ]]; then amino=M
    elif [[ $codon == ACT || $codon == ACC || $codon == ACA || $codon == ACG ]]; then amino=T
    elif [[ $codon == AAT || $codon == AAC ]]; then amino=N
    elif [[ $codon == AAA || $codon == AAG ]]; then amino=K
    elif [[ $codon == GTT || $codon == GTC || $codon == GTA || $codon == GTG ]]; then amino=V
    elif [[ $codon == GCT || $codon == GCC || $codon == GCA || $codon == GCG ]]; then amino=A
    elif [[ $codon == GAT || $codon == GAC ]]; then amino=D
    elif [[ $codon == GAA || $codon == GAG ]]; then amino=E
    elif [[ $codon == GGT || $codon == GGC || $codon == GGA || $codon == GGG ]]; then amino=G
    else break
    fi
    protein=$protein$amino
  done
  if [[ $initial_codon == ATG || $initial_codon == GTG || $initial_codon == TTG ]]; then
    protein="M${protein:1}"
  fi
  if [[ -n $protein ]]; then
    printf '>%s\n' "$header" >> 03_proteinas/orf.faa
    for ((position=0; position<${#protein}; position+=60)); do
      printf '%s\n' "${protein:position:60}" >> 03_proteinas/orf.faa
    done
  fi
}
mkdir 03_proteinas
printf '' > 03_proteinas/orf.faa
header=
sequence=
while read line; do
  if [[ ${line:0:1} == '>' ]]; then
    if [[ -n $header ]]; then translate_orf; fi
    header=${line:1}
    sequence=
  else
    sequence=$sequence$line
  fi
done < 01_orf/orf.fna
if [[ -n $header ]]; then translate_orf; fi
cat resumen.tsv
printf '\nResultados para %s: %s\n' "$(basename -- "$input")" "$run"
printf 'Archivos: 01_orf/orf.tsv, 01_orf/orf.fna, 02_operones/posibles_operones.tsv, 03_proteinas/orf.faa y resumen.tsv\n'
printf '%s\n' "$input" > origen.txt
  cd "$output"
done
printf '[OK] Análisis terminado para %s muestra(s).\n' "${#files[@]}"
