# ORF-s-tractor

ORF-s-tractor lee un ensamblaje bacteriano `.fna` o una carpeta que contenga varios `.fna`. Por cada genoma crea una carpeta `resultados_<genoma>` dentro del destino elegido y ejecuta tres fases: extracción de ORF, agrupación de posibles operones y traducción a proteínas.

## Ejecución

```bash
bash ORF-s-tractor.sh
```

El script pide rutas absolutas para la entrada y la carpeta de resultados; ambas deben comenzar con `/`. No copia ni mueve los archivos `.fna`. Si la entrada es una carpeta, procesa los `.fna` que contiene. Si no se puede crear `resultados_<genoma>` —por ejemplo, porque ya existe—, el script muestra un error y se detiene. Cambia el nombre del archivo `.fna` o elige otra carpeta de salida.

## Salidas por genoma

```text
resultados_MG1655/
├── 01_orf/
│   ├── orf.fna
│   └── orf.tsv
├── 02_operones/
│   └── posibles_operones.tsv
├── 03_proteinas/
│   └── orf.faa
├── resumen.tsv
└── origen.txt
```

- `orf.fna`: secuencias de ADN de los ORF candidatos.
- `orf.tsv`: contig, inicio, fin, hebra, identificador, longitud e inicios alternativos.
- `posibles_operones.tsv`: pares vecinos del mismo contig y hebra, separados por 4–75 pb; incluye grupo, ORF y distancia.
- `orf.faa`: traducción de los ORF a proteínas.
- `resumen.tsv`: número de contigs, ORF candidatos y posibles operones.

El agrupamiento ordena las coordenadas con `sort` y compara posiciones consecutivas con AWK. Los ORF superpuestos no se agrupan. Proximidad y orientación solo identifican posibles operones; no confirman un promotor compartido ni transcripción conjunta.

Los ORF se buscan con inicios ATG, GTG y TTG, y finales TAA, TAG y TGA, en los seis marcos. Los contigs se tratan como lineales y una base ambigua interrumpe la búsqueda.

La salida de proteínas queda en `03_proteinas/orf.faa`; A-Nota-el-hambre se actualizará después para leer esa ubicación.