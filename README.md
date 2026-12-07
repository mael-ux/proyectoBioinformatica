# Pipeline Bioinformático: De FASTQ a GWAS en *Saccharomyces cerevisiae*

Pipeline automatizado, modular y reproducible en **Snakemake** para el procesamiento de datos de secuenciación masiva (WGS) de *S. cerevisiae* —desde lecturas crudas en formato FASTQ hasta el llamado conjunto de variantes, anotación funcional con **SnpEff** (`R64-1-1.115`) y un estudio de asociación de genoma completo (GWAS) a escala poblacional con **PLINK 2** para resistencia a sulfato de cobre (`YPDCUSO410MM`).

---

## Estructura del Repositorio

```text
fastq-to-gwas/
├── Snakefile                    # Orquestador principal del pipeline (Días 1–3)
├── config.yaml                  # Parámetros globales (URLs, hilos, fenotipo, base SnpEff)
├── environment.yml              # Entorno Conda/Mamba reproducible
├── config/
│   ├── samples.tsv              # Muestras de prueba (CRL, BVH) y URLs de ENA
│   └── sample_id_mapping.tsv    # Mapeo de cepas diploides euploides (Peter et al., 2018)
├── modules/
│   ├── preprocessing/           # Descarga FASTQ, referencia R64 (chr I–XVI) y QC (fastp)
│   ├── alignment/               # Alineamiento (bwa-mem) y procesamiento BAM (samtools)
│   ├── variants/                # Llamado conjunto, filtrado (bcftools) y anotación (SnpEff)
│   └── gwas/                    # QC poblacional, PCA, GLM (PLINK 2) y gráficas
├── scripts/
│   ├── rename_reference.py      # Filtra cromosomas nucleares I–XVI y renombra FASTA/GFF3
│   ├── prepare_gwas_inputs.py   # Cruza cepas diploides euploides con matriz fenotípica
│   └── plot_gwas.py             # Genera Manhattan plot, QQ plot y tabla de genes candidatos
├── docs/                        # Diagramas DAG del flujo de trabajo
└── results/                     # Reportes QC, estadísticas, tablas de hits y figuras
Requisitos e InstalaciónEl pipeline fue diseñado y ejecutado en macOS utilizando Mamba/Conda y Snakemake 9.Clonar el repositorio:Bashgit clone <URL-DE-TU-REPOSITORIO>
cd fastq-to-gwas
Crear y activar el entorno:Bashmamba env create -f environment.yml
mamba activate yeast-gwas
Instrucciones de EjecuciónVerificar el flujo de trabajo (Dry-Run):Bashsnakemake --dry-run
Ejecutar el pipeline completo (Días 1–3):Bashsnakemake --cores 4 --rerun-incomplete
Ejecutar únicamente el módulo GWAS (Día 3, sin descarga de FASTQs):Bashsnakemake --cores 4 \
  results/figures/manhattan_YPDCUSO410MM.png \
  results/figures/qq_YPDCUSO410MM.png \
  results/gwas/top_hits_YPDCUSO410MM.tsv
Generar el diagrama DAG del pipeline:Bashsnakemake --dag | dot -Tsvg > docs/dag_full.svg
Diagramas DAG del Flujo de TrabajoDía 1: Control de Calidad y AlineamientoPipeline Completo (Días 1–3)Figuras Generadas (GWAS: YPDCUSO410MM)Manhattan PlotQQ PlotInterpretación de Resultados1. Control de Calidad, Alineamiento y Llamado de Variantes (Días 1–2)Muestras evaluadas: Cepas diploides euploides BVH y CRL alineadas contra el genoma de referencia S. cerevisiae R64 (16 cromosomas nucleares I–XVI).Métricas de alineamiento (samtools flagstat):BVH: 7,299,303 lecturas mapeadas (87.02%; 7,272,124 mapeo primario, 86.98%).CRL: 5,959,271 lecturas mapeadas (84.02%; 5,939,559 mapeo primario, 83.98%).Variantes filtradas y anotadas: Tras el llamado conjunto con bcftools y filtrado de calidad, se retuvieron 83,798 SNPs (results/variants/filtered.stats.txt), los cuales fueron anotados funcionalmente con SnpEff (R64-1-1.115) en results/variants/annotated.vcf.gz.2. Estudio de Asociación de Genoma Completo — Resistencia a Cobre (Día 3)Panel analizado: Matriz genotípica de los 1,011 genomas de S. cerevisiae (Peter et al., 2018), filtrada a cepas diploides euploides con fenotipo disponible en YPDCUSO410MM (sulfato de cobre 10 mM). Tras el control de calidad en PLINK 2 (--maf 0.05 --geno 0.05 --mind 0.1), se evaluaron 76,748 variantes ajustando por los primeros 10 componentes principales (PCA).Locus principal identificado (rsYHR055C, $P = 4.63 \times 10^{-50}$): La señal más fuerte corresponde a YHR055C (CUP1-2), una metalotioneína de unión a cobre cuya amplificación en número de copias (CNV) es el mecanismo clásico y causal de resistencia a cobre en S. cerevisiae. En la matriz publicada de PLINK, las variantes de número de copias (CNVs) se codifican en el cromosoma auxiliar X (23), lo que explica su posición destacada en la tabla de resultados.Inflación genómica ($\lambda_{GC} = 3.103$): Se identificaron 462 variantes por encima del umbral de Bonferroni ($p < 6.51 \times 10^{-7}$) y una marcada desviación en el QQ plot. Este nivel de inflación es característico de S. cerevisiae debido a su fuerte estructura poblacional clonal y parentesco críptico entre clados (p. ej., cepas vitivinícolas vs. silvestres), los cuales no se corrigen por completo usando únicamente 10 PCs en un modelo lineal estándar (--glm). Para controlar $\lambda_{GC}$ hacia ~1.0, el siguiente paso estándar consiste en aplicar un Modelo Lineal Mixto (LMM) que incorpore una matriz de parentesco genético (kinship).