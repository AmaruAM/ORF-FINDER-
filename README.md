# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes bacterianos y búsqueda de proteínas asociadas con limitación nutricional en *Escherichia coli*.

```bash
wget -O ORF-s-tractor.zip https://raw.githubusercontent.com/AmaruAM/ORF-FINDER-/main/ORF-s-tractor.zip
unzip ORF-s-tractor.zip
cd ORF-s-tractor
bash ORF-s-tractor.sh
```

ORF-s-tractor lee uno o varios archivos `.fna` sin moverlos y crea una carpeta `resultados_<genoma>` por muestra. En `01_orf/` guarda las secuencias de ORF (`orf.fna`), sus coordenadas (`orf.tsv`) y las proteínas traducidas (`orf.faa`). A-Nota-el-hambre compara esas proteínas con un catálogo local.

**Alcance de esta versión de prueba:** cada `.fna` debe contener un solo registro FASTA y únicamente bases A/C/G/T. Está preparada para las pruebas con los genomas completos MG1655 y W3110; no procesa ensamblajes fragmentados con varios contigs ni secuencias con bases ambiguas.