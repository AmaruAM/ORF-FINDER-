# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes bacterianos y búsqueda de proteínas asociadas con limitación nutricional en *Escherichia coli*.

```bash
wget -O ORF-s-tractor.zip https://raw.githubusercontent.com/AmaruAM/ORF-FINDER-/main/ORF-s-tractor.zip
unzip ORF-s-tractor.zip
cd ORF-s-tractor
bash ORF-s-tractor.sh
```

ORF-s-tractor lee uno o varios archivos `.fna` sin moverlos y crea una carpeta `resultados_<genoma>` por muestra. En `01_orf/` guarda las secuencias de ORF (`orf.fna`), sus coordenadas (`orf.tsv`) y las proteínas traducidas (`orf.faa`). Para reducir la salida conserva un candidato principal por codón de parada; el inicio puede quedar extendido respecto al gen real. A-Nota-el-hambre compara las proteínas traducidas con las 78 secuencias de tu catálogo local `marcadores.tsv` mediante BLASTP local.

Para instalar BLAST+ en Google Cloud Shell o Debian/Ubuntu:

```bash
sudo apt-get update && sudo apt-get install -y ncbi-blast+
```

Después ejecuta `bash A-Nota-el-hambre.sh` y proporciona la ruta de la corrida de ORF-s-tractor y la ruta absoluta del catálogo `marcadores.tsv`. El script crea la base BLAST desde ese catálogo; no descarga una base general de proteínas.

**Alcance de esta prueba:** cada `.fna` debe contener un solo registro FASTA y únicamente bases A/C/G/T. Está preparada para MG1655 y W3110; no procesa ensamblajes fragmentados con varios contigs ni secuencias con bases ambiguas.
