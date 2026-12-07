# A-Nota-el-hambre

Prueba de búsqueda local para comparar las proteínas ORF de ORF-s-tractor contra el catálogo propio `marcadores.tsv`, con 78 proteínas de referencia asociadas con limitación nutricional en *Escherichia coli*. El script **no descarga ni consulta bases de datos generales**: construye una base BLAST local a partir de las secuencias del catálogo.

El catálogo reúne nueve sistemas relacionados con limitación nutricional. Es un panel de referencia, no una lista exhaustiva de todos los genes de starvation y no mide expresión. Un alineamiento indica similitud de secuencia; por sí solo no demuestra función ni actividad durante starvation.

## Requisito e instalación

Se necesita Bash, BLAST+ (`makeblastdb` y `blastp`) y las herramientas de terminal usadas para leer y unir tablas (`awk`, `sort`, `head`, `cut`, `paste` y `sed`). El instalador del ZIP instala BLAST+ si falta. Para instalarlo por separado en Google Cloud Shell o Debian/Ubuntu:

```bash
sudo apt-get update && sudo apt-get install -y ncbi-blast+
```

El paquete `ncbi-blast+` incluye las aplicaciones BLAST+; `makeblastdb` construye una base local desde FASTA y `blastp` compara secuencias de proteína contra una base de proteínas. Consulta el manual oficial de NCBI y el paquete de Debian [1,2].

## Ejecución

Ejecuta el script después de procesar las dos muestras con ORF-s-tractor:

```bash
bash "$HOME/ORF-s-tractor/scripts/A-Nota-el-hambre.sh"
```

Cuando pregunte, indica:

1. La ruta absoluta de la carpeta de salida de ORF-s-tractor que contiene las subcarpetas `resultados_MG1655`, `resultados_W3110` (o los nombres que tengan tus muestras).
2. La ruta absoluta de tu `marcadores.tsv`, normalmente `$HOME/ORF-s-tractor/scripts/catalogo/marcadores.tsv`.

Para seguir el ejemplo del README de ORF-s-tractor, pega las rutas que muestran `echo "$HOME/ORF-s-tractor/corridas/demo"` y `echo "$HOME/ORF-s-tractor/scripts/catalogo/marcadores.tsv"`. Puedes usar Tab para completar rutas en la terminal.

El script detecta las muestras a partir de `origen.txt` y usa sus proteínas ya traducidas en `01_orf/orf.faa`. No vuelve a traducir el ADN.

## Configuración de esta prueba

El script prepara temporalmente un FASTA de las referencias desde las columnas `gen` y `secuencia_aa` del catálogo. Luego ejecuta `makeblastdb` con `-dbtype prot` y compara cada `orf.faa` contra esa base local mediante `blastp`. Los archivos auxiliares se guardan en `A-Nota-el-hambre/temporales` y se eliminan con `rm -r` al terminar la corrida. Por muestra se guardan el alineamiento crudo y un resumen; además, se crea una tabla comparativa entre las muestras.

La búsqueda usa estos parámetros:

- `-evalue 1e-5`: umbral exploratorio para guardar alineamientos con evidencia estadística más sólida.
- `-max_target_seqs 78`: permite reportar hasta las 78 proteínas del catálogo por consulta.
- `-outfmt 6`: genera una tabla tabulada sin comentarios. Los ORF sin alineamientos no aparecen como filas; la tabla de 78 genes los podrá marcar como `sin_hit`.
- Campos solicitados: ORF (`qseqid`), gen de referencia (`sseqid`), identidad (`pident`), coordenadas del alineamiento en la referencia (`sstart`, `send`), longitud de referencia (`slen`), E-value y cobertura del ORF en cada alineamiento (`qcovhsp`).

Los campos y formatos de salida están documentados por NCBI [1]. La tabla cruda conserva las coordenadas y el E-value de cada alineamiento. Para el resumen, el script ordena por gen, menor E-value y luego mayor identidad, filtra las filas del gen con AWK y toma la primera con `head -n 1`. Los resúmenes recorren los genes en el orden del catálogo para que `paste` pueda unirlos fila por fila. BLASTP entrega la cobertura directamente en `qcovhsp`. Este valor indica el porcentaje de la proteína del ORF (la consulta) cubierto por el alineamiento seleccionado. `resumen_78.tsv` muestra gen, identidad y cobertura para cada muestra. `comparacion_identidad.tsv` pone identidad y cobertura de cada cepa lado a lado. Los genes sin alineamiento aparecen como `sin_hit`.

## Salida

Los resultados se guardan dentro de la carpeta de corrida seleccionada:

```text
A-Nota-el-hambre/
├── resultados_MG1655/
│   ├── blastp.tsv
│   └── resumen_78.tsv
├── resultados_W3110/
│   ├── blastp.tsv
│   └── resumen_78.tsv
└── comparacion_identidad.tsv
```

Los nombres de las carpetas de muestra corresponden a las subcarpetas que creó ORF-s-tractor. Cada `blastp.tsv` contiene los alineamientos de esa muestra, sin comentarios de BLAST. Cada `resumen_78.tsv` presenta los 78 genes, la identidad y la cobertura del ORF (`cobertura_orf_pct`). `comparacion_identidad.tsv` incluye para cada gen la identidad y la cobertura del ORF de cada cepa en columnas separadas. Si un gen no tuvo alineamiento que supere el umbral, muestra `sin_hit` en sus campos. La comparación expresa similitud de cada cepa con la proteína de referencia, no una identidad directa entre los alelos de ambas cepas. Se requieren al menos dos muestras para crear esta tabla. Si la carpeta `A-Nota-el-hambre` ya existe en la corrida, el script se detiene para evitar sobrescribir resultados.

Para inspeccionar unas líneas en la terminal:

```bash
resultados="$HOME/ORF-s-tractor/corridas/demo/A-Nota-el-hambre"
head -n 6 "$resultados/resultados_MG1655/resumen_78.tsv"
head -n 6 "$resultados/comparacion_identidad.tsv"
```

## Referencias

1. National Center for Biotechnology Information. BLAST® Command Line Applications User Manual: building a local database; custom tabular output; BLAST command-line options. https://www.ncbi.nlm.nih.gov/books/NBK279690/
2. Debian Packages. `ncbi-blast+` package. https://packages.debian.org/bookworm/ncbi-blast+
3. Peterson CN, Mandel MJ, Silhavy TJ. *Escherichia coli* starvation diets: essential nutrients weigh in distinctly. J Bacteriol. 2005. PMID: 16267278. https://pmc.ncbi.nlm.nih.gov/articles/PMC1280323/
4. Shimizu K. Regulation Systems of Bacteria such as *Escherichia coli* in Response to Nutrient Limitation and Environmental Stresses. Metabolites. 2014. PMID: 24958385. https://pmc.ncbi.nlm.nih.gov/articles/PMC4018673/
5. Irving SE, Choudhury NR, Corrigan RM. The stringent response and physiological roles of (pp)pGpp in bacteria. Nat Rev Microbiol. 2021. doi:10.1038/s41579-020-00470-y.
6. Moreau PL. Regulation of phosphate starvation-specific responses in *Escherichia coli*. Microbiology. 2023. doi:10.1099/mic.0.001312. https://pmc.ncbi.nlm.nih.gov/articles/PMC10191379/
7. RpoS and the bacterial general stress response. Microbiol Mol Biol Rev. 2024. doi:10.1128/mmbr.00151-22. https://pmc.ncbi.nlm.nih.gov/articles/PMC10966952/
