# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes bacterianos y búsqueda de proteínas asociadas con limitación nutricional en *Escherichia coli*.

```bash
wget -O ORF-s-tractor.zip https://raw.githubusercontent.com/AmaruAM/ORF-FINDER-/main/ORF-s-tractor.zip
unzip ORF-s-tractor.zip
cd ORF-s-tractor
./ORF-s-tractor.sh
```

ORF-s-tractor extrae ORF, agrupa ORF vecinos como posibles operones y traduce sus secuencias a proteínas. A-Nota-el-hambre compara esas proteínas con su catálogo local. Consulta los README dentro de `ORF-s-tractor/` para parámetros, salidas y referencias.
