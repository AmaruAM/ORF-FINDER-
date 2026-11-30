# ORF-s-tractor + A-Nota-el-hambre

Análisis de ensamblajes bacterianos y búsqueda de proteínas asociadas con limitación nutricional en *Escherichia coli*.

```bash
wget -O ORF_Scout.zip https://github.com/AmaruAM/ORF-FINDER-/raw/main/ORF_Scout.zip
unzip ORF_Scout.zip
cd ORF_Scout
./ORF-s-tractor.sh
```

ORF-s-tractor predice ORF, agrupa posibles operones y calcula composición GC. A-Nota-el-hambre compara las proteínas de cada cepa con un catálogo local y guarda los resultados por cepa. Consulta `ORF_Scout/README_ORF.md` y `ORF_Scout/README_Starvation.md` para ver parámetros, interpretación de tablas y referencias.