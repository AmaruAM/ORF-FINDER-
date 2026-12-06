#!/bin/bash
# ORF-s-tractor: extracción de ORF, posibles operones y proteínas.

echo 'ORF-s-tractor'
read -e -p 'Ruta de un archivo .fna o carpeta con archivos .fna: ' input_path
read -e -p 'Carpeta donde guardar los resultados: ' output

if [ -z "$input_path" ] || [ -z "$output" ]; then
  echo 'Debes indicar la entrada y la carpeta de salida.' >&2
  exit 1
fi
if [ "${input_path:0:2}" = "~/" ]; then input_path="$HOME/${input_path:2}"; fi
if [ "${output:0:2}" = "~/" ]; then output="$HOME/${output:2}"; fi
if [ "${input_path:0:1}" != "/" ]; then input_path="$PWD/$input_path"; fi
if [ "${output:0:1}" != "/" ]; then output="$PWD/$output"; fi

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
  if [ -d "$run" ] || [ -f "$run" ]; then
    echo "Ya existe la corrida '$run'. Seleccione otro nombre para el .fna o una carpeta de salida distinta." >&2
    exit 1
  fi
  mkdir "$run"
  cd "$run"

# ==============================
# FASE 1. EXTRACCIÓN DE ORF
# Lee el FASTA y guarda secuencias, coordenadas y datos de cada ORF.
# ==============================

mkdir 01_orf
printf '[1/3] Buscando ORF en %s...\n' "$(basename -- "$input")"
awk '
function fail(msg) {bad=1; print msg > "/dev/stderr"; exit 1}
function revcomp(s,    i,t) {
  for(i=length(s);i>0;i--) t=t comp[substr(s,i,1)]
  return t
}
function scan(strand,frame,    p,step,c,first,nalt,alts,j,a,b,nt,len,anchor,id) {
  step=(strand=="+" ? 3 : -3)
  for(p=(step>0 ? 1+frame : length(seq)-2-frame); p>=1 && p+2<=length(seq); p+=step) {
    c=substr(seq,p,3)
    if(c ~ /[^ACGT]/) {first=0; nalt=0; continue}
    if(step<0) c=reversecodon[c]
    if(c in start) {
      if(!first) first=p
      else positions[++nalt]=p
    }
    if(c!="TAA" && c!="TAG" && c!="TGA") continue
    if(first && (p-first)*(step>0?1:-1)+3>=150) {
      a=(step>0?first:p); b=(step>0?p:first)+2
      nt=substr(seq,a,b-a+1)
      if(step<0) nt=revcomp(nt)
      len=length(nt); alts=""
      for(j=1;j<=nalt;j++) {
        if((p-positions[j])*(step>0?1:-1)+3<150) break
        anchor=positions[j]+(step<0?2:0)
        alts=alts (alts?",":"") anchor
      }
      id=sprintf("ORF_%07d",++count)
      print ">" id " " contig ":" a "-" b "(" strand ")" > fasta
      for(j=1;j<=len;j+=80) print substr(nt,j,80) > fasta
      print contig,a,b,strand,id,len,(alts?alts:".") > rows
    }
    first=0; nalt=0
  }
}
function finish(    f,copy,i) {
  if(contig=="") return
  seq=""
  for(i=1;i<=chunks;i++) {seq=seq chunk[i]; delete chunk[i]}
  seq=seq buffer; buffer=""; chunks=0
  if(!length(seq)) fail("Contig vacío: " contig)
  for(f=0;f<3;f++) {scan("+",f); scan("-",f)}
}
BEGIN {
  OFS="\t"; rows="01_orf/orf.tsv"; fasta="01_orf/orf.fna"
  printf "" > fasta
  print "contig","inicio","fin","hebra","id","longitud_pb","inicios_alt_5p" > rows
  comp["A"]="T";comp["C"]="G";comp["G"]="C";comp["T"]="A"
  for(i in comp) for(j in comp) for(k in comp) reversecodon[i j k]=comp[k] comp[j] comp[i]
  split("ATG GTG TTG",list," ")
  for(i in list) start[list[i]]=1
}
{ sub(/\r$/,"") }
/^>/ {
  finish(); header=substr($0,2); sub(/^[[:space:]]+/,"",header)
  split(header,fields,/[[:space:]]+/); contig=fields[1]
  if(!length(contig) || seen[contig]++) fail("Identificador FASTA vacío o repetido: " contig)
  ncontigs++; seq=""; next
}
{
  gsub(/[[:space:]]/,""); if(!length($0)) next
  if(!length(contig)) fail("Secuencia sin encabezado FASTA.")
  line=toupper($0)
  if(line ~ /[^ACGTRYSWKMBDHVN]/) fail("Símbolo de ADN inválido en " contig)
  buffer=buffer line
  if(length(buffer)>=32768) {chunk[++chunks]=buffer; buffer=""}
}
END {
  if(bad) exit 1
  finish()
  print "contigs",ncontigs
  print "orf_candidatos",count+0
}' "$input" > resumen.tsv
printf 'ORF candidatos: %s. ADN guardado.\n' "$(grep '^orf_candidatos' resumen.tsv | cut -f2)"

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
