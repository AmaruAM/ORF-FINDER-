# ORF-s-tractor

ORF-s-tractor analiza ensamblajes bacterianos en FASTA de ADN. Predice ORF completos de al menos 150 pb y calcula su composición GC. La predicción por codones no equivale a una anotación funcional definitiva.

## Ejecución

Inicia el script y proporciona la ruta de un archivo `.fna` o de una carpeta que contenga archivos `.fna`. Después indica dónde guardar los resultados. Si indicas una carpeta, procesa los `.fna` que contiene (sin buscar dentro de subcarpetas).

```bash
bash ORF-s-tractor.sh
```

También se puede indicar ambas rutas directamente:

```bash
bash ORF-s-tractor.sh /ruta/ensamblaje.fna /ruta/resultados
bash ORF-s-tractor.sh /ruta/carpeta_con_fna /ruta/resultados
```

El script crea una carpeta por muestra dentro del destino. Si una carpeta con ese nombre ya existe, agrega un sufijo numérico como `_2`. No copia el ensamblaje de entrada. Para ejecutar A-Nota-el-hambre, usa después la carpeta de resultados como entrada.

```text
resultados/
├── MG1655/
│   ├── 01_orf/
│   │   ├── orf.fna       ADN de los ORF candidatos
│   │   ├── orf.faa       traducción de los ORF a proteínas
│   │   └── orf.tsv       coordenadas, hebra, longitud, inicio y GC
│   ├── 02_operones/
│   │   └── grupos.tsv    grupos de ORF cercanos
│   ├── 03_gc/
│   │   └── gc.tsv        GC por ORF y diferencia frente al genoma
│   ├── resumen.tsv
│   └── origen.txt        ruta del ensamblaje procesado
└── otra_cepa/
    └── misma estructura por muestra
```

## Archivos y criterios

- `orf.fna` contiene la secuencia de ADN de cada candidato, incluido el codón STOP. `orf.faa` contiene su traducción sin el STOP terminal.
- `orf.tsv` contiene una fila por ORF: contig, coordenadas inclusivas, hebra, identificador, longitud, inicios alternativos y GC.
- Se buscan los inicios ATG, GTG y TTG y los STOP TAA, TAG y TGA en los seis marcos. Se conservan ORF completos desde 150 pb. Los contigs se tratan como lineales y una base ambigua interrumpe la búsqueda.
- `02_operones/grupos.tsv` agrupa ORF no solapados del mismo contig y hebra, cuando la separación entre el final de uno y el inicio del siguiente es de 0 a 75 pb. La proximidad propone grupos candidatos; no confirma un promotor ni una transcripción conjunta.
- `03_gc/gc.tsv` presenta para cada ORF el GC ya calculado en `orf.tsv` y `delta_pp`, la diferencia en puntos porcentuales frente al GC global. El script cuenta las bases A/C/G/T y G/C del genoma con `grep -oi` y `wc -l`; AWK calcula el porcentaje global. Luego AWK lee los campos de `orf.tsv` y crea una tabla con todos los ORF y su diferencia frente al genoma. No hay filtro de atípicos ni etiqueta de adquisición.
- `resumen.tsv` informa contigs, número de ORF, GC del ensamblaje, grupos posibles, ORF agrupados, ORF de al menos 300 pb usados como referencia descriptiva y tiempo.

Se requiere Bash 4+, AWK y utilidades habituales de GNU (`sort`, `tail`, `grep`, `cut`, `wc`). AWK busca ORF y calcula el GC de cada uno durante la primera lectura; `grep` y `wc` cuentan G/C y bases canónicas del genoma completo; AWK usa `BEGIN`, `NR`, campos (`$5`, `$6`, `$8`) y resta para crear la tabla de GC. La corrida avanza por muestra: ORF y proteína, posibles operones, GC; luego procesa el siguiente `.fna`.

## Análisis posterior con A-Nota-el-hambre

Para analizar todas las muestras generadas en una carpeta de resultados, ejecuta A-Nota-el-hambre por separado:

```bash
bash A-Nota-el-hambre.sh --orf /ruta/resultados_orf /ruta/resultados_starvation 1
```

## Traducción de ADN a proteína

La traducción se realiza con Bash. El bucle `while read` reúne las líneas de cada registro FASTA. Luego un bucle `for` extrae codones de tres bases con `${secuencia:posición:3}`; una serie de condicionales `if/elif` asigna el aminoácido correspondiente y detiene la traducción al llegar a un codón STOP. Los codones de inicio GTG y TTG se representan como metionina en la primera posición.

La guía de la semana 10 enseña a extraer codones por posición, la semana 13 los bucles `for` y la semana 14 los condicionales. La tabla completa de correspondencia de codones se incorpora al script usando el código genético bacteriano; la guía no ofrece por sí sola una rutina completa de traducción.

- [Sesión 10: subcadenas y lectura de codones](https://github.com/1ABL0014/Principios_Programacion_Bioinformatica/blob/main/Sesion_10/README.md)
- [Sesión 13: bucles for](https://github.com/1ABL0014/Principios_Programacion_Bioinformatica/blob/main/Sesion_13/README.md)
- [Sesión 14: if, elif y else](https://github.com/1ABL0014/Principios_Programacion_Bioinformatica/blob/main/Sesion_14/README.md)

## Referencias

1. NCBI ORFfinder. https://www.ncbi.nlm.nih.gov/orffinder/
2. NCBI Genetic Codes. https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
