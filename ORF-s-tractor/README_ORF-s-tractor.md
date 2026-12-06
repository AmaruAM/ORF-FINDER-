# ORF-s-tractor

ORF-s-tractor analiza uno o varios ensamblajes bacterianos en formato FASTA. Para cada muestra realiza tres etapas: extrae ORF completos de al menos 150 pb, agrupa ORF vecinos como posibles operones y traduce los ORF a proteínas.

## Ejecución

```bash
bash ORF-s-tractor.sh
```

El menú pide la ruta de un archivo `.fna` o de una carpeta con archivos `.fna`, y luego la carpeta de salida. También se pueden indicar ambas rutas como argumentos:

```bash
bash ORF-s-tractor.sh /ruta/ensamblaje.fna /ruta/resultados
bash ORF-s-tractor.sh /ruta/carpeta_con_fna /ruta/resultados
```

Si se indica una carpeta, procesa los archivos `.fna` que contiene. Crea una carpeta por muestra; si el nombre ya existe, añade un sufijo numérico.

## Salidas por muestra

```text
muestra/
├── 01_orf/
│   ├── orf.fna
│   ├── orf.faa
│   └── orf.tsv
├── 02_operones/
│   └── posibles_operones.tsv
├── resumen.tsv
└── origen.txt
```

- `orf.fna`: secuencias de ADN de los ORF candidatos.
- `orf.faa`: proteínas traducidas de esas secuencias.
- `orf.tsv`: contig, inicio, fin, hebra, identificador, longitud e inicios alternativos.
- `posibles_operones.tsv`: pares vecinos del mismo contig y hebra, separados por 4–75 pb. Cada fila indica el grupo, los dos ORF y su distancia.
- `resumen.tsv`: número de contigs, ORF candidatos, posibles operones y tiempo de ejecución.

El agrupamiento ordena las coordenadas con `sort` y compara posiciones consecutivas con campos y condicionales de AWK. Los ORF superpuestos no se agrupan. La cercanía y orientación sirven como criterio exploratorio: por sí solas no confirman un promotor compartido ni la transcripción conjunta.

Se buscan los inicios ATG, GTG y TTG y los STOP TAA, TAG y TGA en los seis marcos. Los contigs se tratan como lineales y una base ambigua interrumpe la búsqueda.

## Usar los resultados con A-Nota-el-hambre

Después de ORF-s-tractor, se puede pasar la carpeta de resultados a A-Nota-el-hambre:

```bash
bash A-Nota-el-hambre.sh --orf /ruta/resultados_orf /ruta/resultados_hambre 1
```
