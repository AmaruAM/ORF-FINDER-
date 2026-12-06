# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes de *Escherichia coli* y búsqueda de proteínas asociadas con respuesta a limitación nutricional.

```bash
wget -O ORF-s-tractor.zip https://raw.githubusercontent.com/AmaruAM/ORF-FINDER-/main/ORF-s-tractor.zip
unzip ORF-s-tractor.zip
cd ORF-s-tractor
bash ORF-s-tractor.sh
```

ORF-s-tractor valida archivos `.fna`, extrae candidatos de ORF en las dos hebras y seis marcos, guarda sus secuencias, coordenadas y traducciones. Para reducir la salida, conserva un candidato principal por cada codón de parada. A-Nota-el-hambre compara las proteínas con el catálogo local de 79 marcadores mediante BLASTP.

Consulta `ORF-s-tractor/README_ORF-s-tractor.md` y `ORF-s-tractor/README_A-Nota-el-hambre.md` para conocer los parámetros, las salidas y sus limitaciones.
