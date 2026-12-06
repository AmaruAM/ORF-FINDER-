# ORF-s-tractor

ORF-s-tractor procesa archivos `.fna` para generar candidatos a ORF de proteínas. Esta versión de prueba se enfoca en genomas completos como MG1655 y W3110.

## Entrada

El programa acepta un archivo `.fna` o una carpeta con varios `.fna`. Cada archivo debe contener un solo registro FASTA y solo bases A, C, G y T. No procesa ensamblajes fragmentados con varios contigs ni bases ambiguas.

## Ejecución

```bash
bash ORF-s-tractor.sh
```

El programa pregunta la ruta de entrada y la carpeta donde guardará los resultados. Crea una carpeta `resultados_<genoma>` por muestra.

## Fases

1. **Validación:** comprueba que cada archivo tenga un solo encabezado FASTA, una secuencia no vacía y bases A/C/G/T.
2. **Extracción de ORF:** revisa las dos hebras y los tres marcos de lectura. Considera inicios ATG, GTG y TTG, y paradas TAA, TAG y TGA. Para cada parada conserva el candidato más largo que supera 258 pb; los inicios posteriores dentro del mismo tramo no se guardan como ORF separados.
3. **Traducción:** traduce el ADN de cada ORF a una secuencia de aminoácidos.

Esta regla reduce las salidas, pero puede extender un ORF por delante del inicio biológico real. Por eso son candidatos para la búsqueda posterior, no una anotación definitiva de genes. La búsqueda de ORF tampoco confirma expresión ni función proteica.

## Salidas por muestra

```text
resultados_MG1655/
├── 01_orf/
│   ├── orf.fna
│   ├── orf.tsv
│   └── orf.faa
├── resumen.tsv
└── origen.txt
```

- `orf.fna`: secuencias de ADN de los ORF candidatos, orientadas 5′ a 3′.
- `orf.tsv`: contig, coordenadas inclusivas, hebra, identificador y longitud en pb.
- `orf.faa`: traducción de los ORF a proteínas. A-Nota-el-hambre lee este archivo junto con `orf.fna` y `orf.tsv` desde `01_orf/`.
- `resumen.tsv`: número de registros procesados y ORF candidatos.
- `origen.txt`: ruta del ensamblaje analizado.
