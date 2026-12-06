#!/usr/bin/env bash
# ORF-s-tractor: predicción de ORF bacterianos y composición genómica.
self=$(realpath -- "$0")

if [[ ${1:-} == --sample ]]; then
  shift
  (($# == 2)) || { echo 'Uso interno incorrecto.' >&2; exit 2; }
  input=$1
  output=$2
  [[ -f $input && -r $input && $input == *.fna ]] || { echo "Archivo .fna ilegible: $input" >&2; exit 1; }
else
  (($# <= 2)) || { echo 'Indica una ruta de entrada y una carpeta de salida.' >&2; exit 2; }
  input=${1:-}
  if [[ -z $input ]]; then
    echo 'ORF-s-tractor'
    echo '1. Procesar un archivo .fna'
    echo '2. Procesar una carpeta con archivos .fna'
    echo 'Elige una opción:'
    read -r input_type
    if [[ $input_type == 1 ]]; then
      echo 'Escribe la ruta del archivo .fna:'
      read -e -r input
    elif [[ $input_type == 2 ]]; then
      echo 'Escribe la ruta de la carpeta con archivos .fna:'
      read -e -r input
    else
      echo 'Opción inválida.' >&2
      exit 2
    fi
  fi
  if [[ $input == "~/"* ]]; then input="$HOME/${input:2}"; fi
  shopt -s nullglob
  if [[ -d $input ]]; then files=("$input"/*.fna); else files=("$input"); fi
  (( ${#files[@]} )) || { echo 'No se encontraron archivos .fna en esa ruta.' >&2; exit 1; }
  for file in "${files[@]}"; do
    [[ -f $file && -r $file && $file == *.fna ]] || { echo "Archivo .fna ilegible: $file" >&2; exit 1; }
  done
  output=${2:-}
  if [[ -z $output ]]; then
    echo 'Escribe la carpeta donde guardar los resultados:'
    read -e -r output
  fi
  [[ -n $output ]] || { echo 'Indica una carpeta de salida.' >&2; exit 1; }
  if [[ $output == "~/"* ]]; then output="$HOME/${output:2}"; fi
  mkdir -p -- "$output"
  output=$(realpath -- "$output")
  printf 'Muestras encontradas: %d\nCarpeta de salida: %s\n' "${#files[@]}" "$output"
  for file in "${files[@]}"; do
    bash "$self" --sample "$file" "$output"
  done
  printf '[OK] Análisis terminado para %d muestra(s).\n' "${#files[@]}"
  exit
fi

input=$(realpath -- "$input")
mkdir -p -- "$output"
output=$(realpath -- "$output")
name=$(basename -- "$input")
name=${name%.*}
[[ -n $name && $name != .* && $name != *'|'* && $input != *$'\t'* && $input != *$'\n'* ]] || { echo 'Nombre de muestra inválido.' >&2; exit 2; }
run="$output/$name"
suffix=2
while [[ -e $run ]]; do
  run="$output/${name}_${suffix}"
  suffix=$((suffix + 1))
done
mkdir -- "$run"
complete=0
trap 'if (( ! complete )); then rm -rf -- "$run"; fi' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
SECONDS=0
cd -- "$run"
# FASE 1. IDENTIFICACIÓN Y TRADUCCIÓN DE ORF
mkdir 01_orf
printf '[1/3] Buscando ORF en %s...\n' "$(basename -- "$input")"
awk '
function fail(msg) {bad=1; print msg > "/dev/stderr"; exit 1}
function revcomp(s,    i,t) {
  for(i=length(s);i>0;i--) t=t comp[substr(s,i,1)]
  return t
}
function scan(strand,frame,    p,step,c,first,nalt,alts,j,a,b,nt,gc,len,anchor,id) {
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
      gc=gsub(/[GC]/,"",nt)
      print contig,a,b,strand,id,len,(alts?alts:"."),sprintf("%.8f",100*gc/len) > rows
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
  copy=seq; global_gc+=gsub(/[GC]/,"",copy)
  copy=seq; canonical+=gsub(/[ACGT]/,"",copy)
  for(f=0;f<3;f++) {scan("+",f); scan("-",f)}
}
BEGIN {
  OFS="\t"; rows="01_orf/orf.tsv"; fasta="01_orf/orf.fna"
  printf "" > fasta
  print "contig","inicio","fin","hebra","id","longitud_pb","inicios_alt_5p","gc_pct" > rows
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
  if(!canonical) fail("Ensamblaje sin bases A/C/G/T.")
  print "contigs",ncontigs
  print "orf_candidatos",count+0
  print "gc_ensamblaje_pct",sprintf("%.8f",100*global_gc/canonical)
}' "$input" > resumen.tsv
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
    printf '>%s\n' "$header" >> 01_orf/orf.faa
    for ((position=0; position<${#protein}; position+=60)); do
      printf '%s\n' "${protein:position:60}" >> 01_orf/orf.faa
    done
  fi
}
printf '' > 01_orf/orf.faa
header=
sequence=
while read -r line; do
  if [[ ${line:0:1} == '>' ]]; then
    if [[ -n $header ]]; then translate_orf; fi
    header=${line:1}
    sequence=
  else
    sequence=$sequence$line
  fi
done < 01_orf/orf.fna
if [[ -n $header ]]; then translate_orf; fi
# FASE 2. AGRUPACIÓN DE POSIBLES OPERONES
printf '[2/3] Agrupando ORF vecinos del mismo contig y hebra...\n'
mkdir 02_operones
printf 'grupo\tcontig\thebra\torf_orden_genomico\tdistancias_pb\n' > 02_operones/grupos.tsv
groups=0
members=0
group_count=0
group_ids=
group_gaps=
previous_contig=
previous_strand=
previous_end=0
last_kept_end=0
flush_group() {
  if (( group_count >= 2 )); then
    groups=$((groups + 1))
    members=$((members + group_count))
    printf '%s\t%s\t%s\t%s\t%s\n' "$groups" "$previous_contig" "$previous_strand" "$group_ids" "$group_gaps" >> 02_operones/grupos.tsv
  fi
}
while IFS=$'\t' read -r contig start end strand id length alt gc; do
  if [[ $contig != "$previous_contig" || $strand != "$previous_strand" ]]; then
    flush_group
    group_count=0
    group_ids=
    group_gaps=
    last_kept_end=0
    previous_contig=$contig
    previous_strand=$strand
  fi
  # Si un ORF se superpone con el anterior, se omite para comparar vecinos no solapados.
  if (( start <= last_kept_end )); then continue; fi
  if (( group_count > 0 )); then
    distance=$((start - previous_end - 1))
    if (( distance >= 0 && distance <= 75 )); then
      group_ids="$group_ids,$id"
      if (( group_count > 1 )); then group_gaps="$group_gaps,"; fi
      group_gaps="$group_gaps$distance"
      group_count=$((group_count + 1))
    else
      flush_group
      group_count=1
      group_ids=$id
      group_gaps=
    fi
  else
    group_count=1
    group_ids=$id
    group_gaps=
  fi
  previous_end=$end
  last_kept_end=$end
done < <(tail -n +2 01_orf/orf.tsv | sort -t $'\t' -k1,1 -k4,4 -k2,2n -k6,6nr)
flush_group
printf 'posibles_operones\t%s\norf_en_grupos\t%s\n' "$groups" "$members" >> resumen.tsv
printf 'Posibles operones agrupados: %s\n' "$groups"

# FASE 3. COMPOSICIÓN GC
printf '[3/3] Comparando GC de cada ORF con el ensamblaje...\n'
mkdir 03_gc
genome_gc=$(grep '^gc_ensamblaje_pct' resumen.tsv | cut -f2)
awk -F '\t' -v genome="$genome_gc" 'BEGIN {
  OFS="\t"; out="03_gc/gc.tsv"
  print "orf","longitud_pb","gc_pct","delta_pp" > out
}
NR>1 {
  delta=$8-genome
  print $5,$6,$8,sprintf("%.4f",delta) > out
  if($6>=300) evaluables++
}
END {print "orf_gc_evaluables",evaluables+0}' 01_orf/orf.tsv >> resumen.tsv
printf 'tiempo_segundos\t%s\n' "$SECONDS" >> resumen.tsv
cat resumen.tsv
printf '\nResultados para %s: %s\n' "$(basename -- "$input")" "$run"
printf 'Archivos: 01_orf/orf.tsv, 01_orf/orf.fna, 01_orf/orf.faa, 02_operones/grupos.tsv, 03_gc/gc.tsv y resumen.tsv\n'
printf '%s\n' "$input" > origen.txt
complete=1
