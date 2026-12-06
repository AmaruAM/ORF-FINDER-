#!/usr/bin/env bash
# Coincidencias de proteínas de respuesta a limitación nutricional en E. coli.
base=$(dirname -- "$(realpath -- "$0")")
catalog="$base/catalogo/marcadores.tsv"

# -------------------- FASE 1. ENTRADA Y VALIDACIÓN DE MUESTRAS --------------------
# Lee las salidas generadas previamente por ORF-s-tractor.

printf 'Fase 1: entrada y validación de muestras\n'
read -e -p 'Ruta absoluta de una muestra o carpeta con varias muestras: ' ruta_orf
read -e -p 'Ruta absoluta de la carpeta nueva para guardar resultados: ' carpeta_salida

if [ -z "$ruta_orf" ] || [ -z "$carpeta_salida" ]; then
  echo 'Debes indicar las dos rutas.'
  exit 1
fi
if [ "${ruta_orf:0:1}" != "/" ] || [ "${carpeta_salida:0:1}" != "/" ]; then
  echo 'Escribe las dos rutas completas, comenzando con /.'
  exit 1
fi
if [ ! -d "$ruta_orf" ]; then
  echo 'La carpeta de entrada no existe.'
  exit 1
fi
if [ ! -f "$catalog" ]; then
  echo 'No se encontró el catálogo de proteínas.'
  exit 1
fi

echo 'A-Nota-el-hambre'
echo '1. Buscar coincidencias por sistema'
echo '2. Buscar coincidencias y comparar variantes'
echo '0. Salir'
read -r -p 'Elige una opción: ' choice

if [ "$choice" = "0" ]; then
  exit 0
elif [ "$choice" != "1" ] && [ "$choice" != "2" ]; then
  echo 'Opción inválida.'
  exit 1
fi

muestras_resultado=()
if [ -f "$ruta_orf/origen.txt" ]; then
  muestras_resultado=("$ruta_orf")
else
  for carpeta_muestra in "$ruta_orf"/*; do
    if [ -f "$carpeta_muestra/origen.txt" ]; then
      muestras_resultado+=("$carpeta_muestra")
    fi
  done
fi
if [ "${#muestras_resultado[@]}" -eq 0 ]; then
  echo 'No se encontraron resultados de ORF-s-tractor en esa carpeta.'
  exit 1
fi

samples=()
labels=()
dirs=()
for carpeta_muestra in "${muestras_resultado[@]}"; do
  dir="$carpeta_muestra/01_orf"
  if [ ! -s "$dir/orf.fna" ] || [ ! -s "$dir/orf.faa" ] || [ ! -s "$dir/orf.tsv" ]; then
    echo "Faltan archivos ORF en: $carpeta_muestra"
    exit 1
  fi
  labels+=("$(basename "$carpeta_muestra")")
  samples+=("$(cat "$carpeta_muestra/origen.txt")")
  dirs+=("$dir")
done

if [ "$choice" = "2" ] && [ "${#samples[@]}" -lt 2 ]; then
  echo 'Para comparar variantes se necesitan al menos dos muestras.'
  exit 1
fi
if [ -e "$carpeta_salida" ]; then
  echo "La carpeta de salida ya existe: $carpeta_salida"
  exit 1
fi
if ! mkdir -p "$carpeta_salida"; then
  echo 'No se pudo crear la carpeta de salida.'
  exit 1
fi
run=$(realpath -- "$carpeta_salida")
printf 'Muestras encontradas: %s\n' "${#samples[@]}"

# -------------------- FASE 2. BÚSQUEDA DE PROTEÍNAS DE STARVATION --------------------
# Compara las proteínas de orf.faa con el catálogo y calcula identidad y cobertura.
printf 'Fase 2: búsqueda de proteínas de starvation\n'
cd "$run"
mkdir tmp
printf 'id\tarchivo\n' > muestras.tsv
printf 'muestra\tsistema\tproteina\taccesion_referencia\torf\tcontig\tinicio\tfin\thebra\tinicio_usado\tidentidad_aa_pct\tcobertura_referencia_pct\tcobertura_orf_pct\tidentidad_adn_pct\taa_comparados\testado\n' > coincidencias.tsv
touch tmp/alelos.tsv
printf 'Proteínas de referencia en el catálogo: %s\n' "$(awk 'END{print NR-1}' "$catalog")"
for i in "${!samples[@]}"; do
  sample=${labels[i]}
  printf '%s\t%s\n' "$sample" "${samples[i]}" >> muestras.tsv
  printf '  Comparando muestra: %s\n' "$sample"
  dir=${dirs[i]}
  awk -F '\t' -v sample="$sample" -v refs="$catalog" -v coords="$dir/orf.tsv" '
  BEGIN{
    OFS="\t"
    getline < refs
    while((getline < refs)>0){systemList[$1]=$2; acc[$1]=$3; protein[$1]=$4; referenceDNA[$1]=$6;index_ref($1)}
    close(refs)
    getline < coords
    while((getline < coords)>0){location[$5]=$1; left[$5]=$2;right[$5]=$3;strand[$5]=$4}
    close(coords)
  }
  # Indexar palabras de cinco aminoácidos para proponer desplazamientos.
  function index_ref(g,   j,word,key) {
    for(j=1;j+4<=length(protein[g]);j++){
      word=substr(protein[g],j,5); freq[word]++; key=word SUBSEP freq[word]
      seedgene[key]=g; seedpos[key]=j
    }
  }
  function evaluate(g,delta,    ref,nr,nq,j,q0,r0,len,c,h,pid,qcov,rcov,tier,score){
    ref=protein[g]; nr=length(ref); nq=length(peptide)
    # Compara desde el inicio del ORF con el desplazamiento propuesto.
    q0=(1+delta>1?1+delta:1); r0=q0-delta
    len=nq-q0+1; if(nr-r0+1<len) len=nr-r0+1
    if(len<30) return
    qcov=100*len/nq; rcov=100*len/nr
    if(qcov<30 || rcov<30) return
    h=0
    for(j=0;j<len;j++){
      c=substr(peptide,q0+j,1)
      if(c==substr(ref,r0+j,1)) h++
    }
    pid=100*h/len
    if(pid<70) return
    tier=(pid>=90 && qcov>=80 && rcov>=80 ? 2 : 1)
    score=2*h-len
    if(tier>level[g] || (tier==level[g] && score>points[g])){
      level[g]=tier;points[g]=score;ident[g]=pid;covQ[g]=qcov;covR[g]=rcov
      span[g]=len;queryBegin[g]=q0;refBegin[g]=r0
    }
  }
  function process(    j,k,p,word,key,g,nq,delta,i,winner,strong,nt,a,b,kind,sets,total,dnaMatches,qnt,rnt,basesCompared,status){
    peptide=proteins[id]
    if(length(peptide)*3+3!=length(dna)){print "FASTA incompatibles para " id > "/dev/stderr"; exit 2}
    delete visited; delete level; delete points
    for(j=1;j+4<=length(peptide);j+=3){
      word=substr(peptide,j,5)
      if(!(word in freq)) continue
      for(k=1;k<=freq[word];k++){
        key=word SUBSEP k;g=seedgene[key];delta=j-seedpos[key]
        if(!((g SUBSEP delta) in visited)){visited[g,delta]=1;evaluate(g,delta)}
      }
    }
    strong=0
    for(g in level) if(level[g]==2) strong++
    for(g in level){
      if(level[g]<1) continue
      if(level[g]==1 || strong>1){
        status=(level[g]==2?"ambiguo":"revisar")
        total=split(systemList[g],sets,",")
        for(i=1;i<=total;i++) print sample,sets[i],g,acc[g],id,location[id],left[id],right[id],strand[id],"no_asignado",sprintf("%.2f",ident[g]),sprintf("%.2f",covR[g]),sprintf("%.2f",covQ[g]),"NA",span[g],status >> "coincidencias.tsv"
        continue
      }
      nt=dna
      a=left[id];b=right[id]
      kind="principal"
      qnt=3*(queryBegin[g]-1)+1;rnt=3*(refBegin[g]-1)+1;basesCompared=3*span[g]
      if(queryBegin[g]+span[g]-1==length(peptide) && refBegin[g]+span[g]-1==length(protein[g])) basesCompared+=3
      dnaMatches=0
      for(j=0;j<basesCompared;j++) if(substr(dna,qnt+j,1)==substr(referenceDNA[g],rnt+j,1)) dnaMatches++
      status=(ident[g]==100 && covQ[g]==100 && covR[g]==100?"identica":"probable")
      if(covQ[g]<100 || covR[g]<100) status="probable_cobertura_parcial"
      total=split(systemList[g],sets,",")
      for(i=1;i<=total;i++) print sample,sets[i],g,acc[g],id,location[id],a,b,strand[id],kind,sprintf("%.2f",ident[g]),sprintf("%.2f",covR[g]),sprintf("%.2f",covQ[g]),sprintf("%.2f",100*dnaMatches/basesCompared),span[g],status >> "coincidencias.tsv"
      print sample,g,nt >> "tmp/alelos.tsv"
    }
  }
  FILENAME==ARGV[1] {
    if(/^>/){split(substr($0,2),header," "); proteinId=header[1]}
    else if(NF) proteins[proteinId]=proteins[proteinId] $0
    next
  }
  /^>/{if(id!="")process();split(substr($0,2),header," ");id=header[1];dna="";next}
  {dna=dna $0}
  END{if(id!="")process()}' "$dir/orf.faa" "$dir/orf.fna"
done
# -------------------- FASE 3. RESULTADOS POR CEPA --------------------
# Resume las asignaciones y separa las coincidencias en carpetas por muestra.
printf 'Fase 3: resumen y tablas por cepa\n'
{ head -n 1 coincidencias.tsv; tail -n +2 coincidencias.tsv | sort -t  -k2,2 -k1,1 -k3,3; } > tmp/coincidencias_todas.tsv
awk -F '\t' -v total="$(awk 'END{print NR-1}' "$catalog")" '
BEGIN{OFS="\t"; print "muestra","proteinas_asignadas","proteinas_en_catalogo","asignadas_pct","candidatos_revision"}
NR>1 {key=$1 SUBSEP $3; if($16=="revisar" || $16=="ambiguo") review[key]=1; else assigned[key]=1; samples[$1]=1}
END{
  while((getline line < "muestras.tsv")>0){
    if(line !~ /^id\t/){split(line,f,"\t");sample=f[1];a=0;r=0
      for(k in assigned)if(index(k,sample SUBSEP)==1)a++
      for(k in review)if(index(k,sample SUBSEP)==1)r++
      print sample,a,total,sprintf("%.2f",100*a/total),r
    }
  }
}' tmp/coincidencias_todas.tsv | tee resumen.tsv
mkdir -p por_cepa
while IFS=$'\t' read -r sample original; do
  [[ $sample == id ]] && continue
  mkdir -p -- "por_cepa/$sample"
  awk -F '\t' -v sample="$sample" 'NR==1 || $1==sample' tmp/coincidencias_todas.tsv > "por_cepa/$sample/coincidencias.tsv"
done < muestras.tsv
rm -f -- coincidencias.tsv
# -------------------- FASE 4. COMPARACIÓN ENTRE PARES DE CEPAS --------------------
# Compara el ADN de las proteínas asignadas entre pares de muestras.
if [ "$choice" = "2" ]; then
  printf 'Fase 4: comparación de variantes entre cepas\n'
  awk -F '\t' -v catfile="$catalog" '
  BEGIN{
    OFS="\t"; variants="variantes.tsv"
    getline < catfile
    while((getline < catfile)>0) genes[++ng]=$1
    close(catfile)
    getline < "muestras.tsv"
    while((getline < "muestras.tsv")>0){split($0,f,"\t");samples[++nm]=f[1]}
    close("muestras.tsv")
  }
  {key=$1 SUBSEP $2;copies[key]++;if(!(key in dna))dna[key]=$3;else if(dna[key]!=$3)mixed[key]=1}
  END{
    print "muestra_A","muestra_B","proteina","estado" > variants
    for(i=1;i<=nm;i++)for(j=i+1;j<=nm;j++)for(g=1;g<=ng;g++){
      a=samples[i] SUBSEP genes[g];b=samples[j] SUBSEP genes[g]
      if(!copies[a]||!copies[b])state="no_evaluable"
      else if(mixed[a]||mixed[b])state="multiples_alelos"
      else state=(dna[a]==dna[b]?"identico":"diferente")
      print samples[i],samples[j],genes[g],state > variants
    }
  }' tmp/alelos.tsv
fi
# -------------------- FASE 5. CIERRE Y UBICACIÓN DE RESULTADOS --------------------
# Informa dónde quedaron las tablas.
printf 'Fase 5: cierre y ubicación de resultados\n'
rm -rf tmp
printf 'Resultados guardados en: %s\n' "$run"
printf '  por_cepa/CEPA/coincidencias.tsv\n  resumen.tsv\n  muestras.tsv\n'
if [ "$choice" = "2" ]; then printf 'Archivo adicional: variantes.tsv\n'; fi
\t' -k2,2 -k1,1 -k3,3; } > tmp/coincidencias_todas.tsv
awk -F '\t' -v total="$(awk 'END{print NR-1}' "$catalog")" '
BEGIN{OFS="\t"; print "muestra","proteinas_asignadas","proteinas_en_catalogo","asignadas_pct","candidatos_revision"}
NR>1 {key=$1 SUBSEP $3; if($16=="revisar" || $16=="ambiguo") review[key]=1; else assigned[key]=1; samples[$1]=1}
END{
  while((getline line < "muestras.tsv")>0){
    if(line !~ /^id\t/){split(line,f,"\t");sample=f[1];a=0;r=0
      for(k in assigned)if(index(k,sample SUBSEP)==1)a++
      for(k in review)if(index(k,sample SUBSEP)==1)r++
      print sample,a,total,sprintf("%.2f",100*a/total),r
    }
  }
}' tmp/coincidencias_todas.tsv | tee resumen.tsv
mkdir -p por_cepa
while IFS=$'\t' read -r sample original; do
  [[ $sample == id ]] && continue
  mkdir -p -- "por_cepa/$sample"
  awk -F '\t' -v sample="$sample" 'NR==1 || $1==sample' tmp/coincidencias_todas.tsv > "por_cepa/$sample/coincidencias.tsv"
done < muestras.tsv
rm -f -- coincidencias.tsv
# -------------------- FASE 4. COMPARACIÓN ENTRE PARES DE CEPAS --------------------
# Compara el ADN de las proteínas asignadas entre pares de muestras.
if [ "$choice" = "2" ]; then
  printf 'Fase 4: comparación de variantes entre cepas\n'
  awk -F '\t' -v catfile="$catalog" '
  BEGIN{
    OFS="\t"; variants="variantes.tsv"
    getline < catfile
    while((getline < catfile)>0) genes[++ng]=$1
    close(catfile)
    getline < "muestras.tsv"
    while((getline < "muestras.tsv")>0){split($0,f,"\t");samples[++nm]=f[1]}
    close("muestras.tsv")
  }
  {key=$1 SUBSEP $2;copies[key]++;if(!(key in dna))dna[key]=$3;else if(dna[key]!=$3)mixed[key]=1}
  END{
    print "muestra_A","muestra_B","proteina","estado" > variants
    for(i=1;i<=nm;i++)for(j=i+1;j<=nm;j++)for(g=1;g<=ng;g++){
      a=samples[i] SUBSEP genes[g];b=samples[j] SUBSEP genes[g]
      if(!copies[a]||!copies[b])state="no_evaluable"
      else if(mixed[a]||mixed[b])state="multiples_alelos"
      else state=(dna[a]==dna[b]?"identico":"diferente")
      print samples[i],samples[j],genes[g],state > variants
    }
  }' tmp/alelos.tsv
fi
# -------------------- FASE 5. CIERRE Y UBICACIÓN DE RESULTADOS --------------------
# Informa el tiempo de ejecución y la carpeta de salida.
printf 'Fase 5: cierre y ubicación de resultados\n'
rm -rf tmp
printf 'Resultados guardados en: %s\n' "$run"
printf '  por_cepa/CEPA/coincidencias.tsv\n  resumen.tsv\n  muestras.tsv\n'
if [ "$choice" = "2" ]; then printf 'Archivo adicional: variantes.tsv\n'; fi
