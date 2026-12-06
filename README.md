# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes bacterianos y búsqueda de proteínas asociadas con limitación nutricional en *Escherichia coli*.

```bash
wget -O ORF-s-tractor.zip https://raw.githubusercontent.com/AmaruAM/ORF-FINDER-/main/ORF-s-tractor.zip
unzip ORF-s-tractor.zip
cd ORF-s-tractor
./ORF-s-tractor.sh
```

ORF-s-tractor predice ORF, calcula la composición GC y traduce las secuencias a proteínas. A-Nota-el-hambre compara las proteínas de cada cepa con un catálogo local y guarda los resultados por cepa. Consulta `ORF-s-tractor/README_ORF-s-tractor.md` y `ORF-s-tractor/README_A-Nota-el-hambre.md` para ver parámetros, interpretación de tablas y referencias.