# Pipeline Bioinformático: De FASTQ a GWAS en *Saccharomyces cerevisiae*

Pipeline automatizado, modular y reproducible en **Snakemake** que utiliza datos genómicos y fenotípicos reales del proyecto **1002 Yeast Genomes** (Peter et al., 2018). Cubre desde lecturas crudas FASTQ (WGS) hasta el llamado conjunto de variantes, la anotación funcional con **SnpEff** (`R64-1-1.115`) y un estudio de asociación de genoma completo (GWAS) con **PLINK 2** para resistencia a sulfato de cobre (`YPDCUSO410MM`). Se procesan los **16 cromosomas nucleares (I–XVI)**.

## Etapas del pipeline

| Día | Etapa | Reglas de Snakemake | Herramientas |
|---|---|---|---|
| 1 | Adquisición y control de calidad de FASTQ | `download_fastq`, `prepare_reference`, `read_qc` | curl, fastp |
| 1 | Alineamiento y procesamiento de BAM | `alignment`, `bam_processing` | bwa-mem, samtools |
| 2 | Llamado conjunto, filtrado y anotación de variantes | `variant_calling`, `variant_filtering`, `variant_annotation` | bcftools, SnpEff |
| 3 | Integración genotipo–fenotipo, QC poblacional y PCA | `extract_gwas_matrix`, `prepare_gwas_inputs`, `gwas_qc_and_pca` | PLINK 2 |
| 3 | GWAS y visualización | `gwas_association`, `gwas_plots_and_hits` | PLINK 2 (`--glm`), matplotlib |

> **Nota sobre el diseño.** Los Días 1–2 se validan con 2 cepas (CRL y BVH; `n_fastq_samples: 2` en `config.yaml`) para mantener la descarga y el cómputo manejables. El GWAS del Día 3 **no** usa esas 2 cepas: usa la matriz genotípica publicada de las 1,011 cepas, cruzada con la matriz fenotípica.

## Estructura del repositorio

```text
proyectoBioinformatica/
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
│   ├── prepare_samples.py       # Genera samples.tsv y sample_id_mapping.tsv desde ENA y la Tabla S1
│   ├── rename_reference.py      # Filtra cromosomas nucleares I–XVI y renombra FASTA/GFF3
│   ├── prepare_gwas_inputs.py   # Cruza cepas diploides euploides con la matriz fenotípica
│   └── plot_gwas.py             # Genera Manhattan plot, QQ plot y tabla de genes candidatos
├── docs/                        # Diagramas DAG del flujo de trabajo
└── results/                     # Reportes QC, estadísticas, tablas de hits y figuras
```

## Requisitos e instalación

El pipeline fue diseñado y ejecutado en macOS con Mamba/Conda y Snakemake 9.

1. Clonar el repositorio:

   ```bash
   git clone https://github.com/mael-ux/proyectoBioinformatica.git
   cd proyectoBioinformatica
   ```

2. Crear y activar el entorno:

   ```bash
   mamba env create -f environment.yml
   mamba activate yeast-gwas
   ```

3. Descargar los datos de entrada del Día 3 (no se versionan por su tamaño; están en `.gitignore`). Del sitio del proyecto 1002 Yeast Genomes se necesitan:

   | Archivo | Ruta esperada por el pipeline |
   |---|---|
   | Matriz genotípica en formato PLINK | `data/gwas_matrix/1011GWASMatrix.tar.gz` |
   | Matriz fenotípica | `data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` |

   La referencia R64 y los FASTQ de las 2 cepas de prueba **sí** se descargan automáticamente (NCBI y ENA).

## Instrucciones de ejecución

Verificar el flujo de trabajo (dry-run):

```bash
snakemake --dry-run
```

Ejecutar el pipeline completo (Días 1–3):

```bash
snakemake --cores 4 --rerun-incomplete
```

Ejecutar únicamente el módulo GWAS (Día 3, sin descarga de FASTQ):

```bash
snakemake --cores 4 \
  results/figures/manhattan_YPDCUSO410MM.png \
  results/figures/qq_YPDCUSO410MM.png \
  results/gwas/top_hits_YPDCUSO410MM.tsv
```

Regenerar los diagramas DAG:

```bash
snakemake --dag | dot -Tsvg > docs/dag_full.svg
```

## Diagramas DAG del flujo de trabajo

**Día 1: control de calidad y alineamiento**

![DAG Día 1](docs/dag_day1.svg)

**Pipeline completo (Días 1–3)**

![DAG completo](docs/dag_full.svg)

## Figuras generadas (GWAS: `YPDCUSO410MM`)

**Manhattan plot**

![Manhattan plot](results/figures/manhattan_YPDCUSO410MM.png)

**QQ plot**

![QQ plot](results/figures/qq_YPDCUSO410MM.png)

La tabla completa de variantes significativas está en [`results/gwas/top_hits_YPDCUSO410MM.tsv`](results/gwas/top_hits_YPDCUSO410MM.tsv).

## Interpretación de resultados

### 1. Control de calidad, alineamiento y llamado de variantes (Días 1–2)

- **Muestras evaluadas:** cepas diploides euploides BVH y CRL, alineadas contra el genoma de referencia *S. cerevisiae* R64 (16 cromosomas nucleares I–XVI).
- **Métricas de alineamiento** (`samtools flagstat`):
  - BVH: 7,299,303 lecturas mapeadas (87.02%; 7,272,124 de mapeo primario, 86.98%).
  - CRL: 5,959,271 lecturas mapeadas (84.02%; 5,939,559 de mapeo primario, 83.98%).
- **Variantes:** tras el llamado conjunto con `bcftools` y el filtrado de calidad (solo SNPs bialélicos, `QUAL>=30`, `DP>=10`, `MQ>=30`) se retuvieron **83,798 SNPs** (`results/variants/filtered.stats.txt`), anotados funcionalmente con SnpEff (`R64-1-1.115`) en `results/variants/annotated.vcf.gz`.

### 2. GWAS: resistencia a cobre (Día 3)

- **Panel analizado:** matriz genotípica de los 1,011 genomas de *S. cerevisiae* (Peter et al., 2018), filtrada a cepas diploides euploides con fenotipo disponible en `YPDCUSO410MM` (sulfato de cobre 10 mM): 610 cepas, 608 tras el filtro de missingness por muestra.
- **Control de calidad** (PLINK 2: `--maf 0.05 --geno 0.05 --mind 0.1`): quedaron **76,748 variantes**. El modelo lineal (`--glm`) se ajustó por los primeros **10 componentes principales** (PCA sobre variantes podadas por LD, `--indep-pairwise 50 5 0.5`).
- **Locus principal** (`rsYHR055C`, $P = 4.63 \times 10^{-50}$): la señal más fuerte corresponde a *YHR055C* (*CUP1-2*), una metalotioneína de unión a cobre cuya amplificación en número de copias (CNV) es el mecanismo clásico y causal de resistencia a cobre en *S. cerevisiae*. En la matriz publicada las CNV vienen codificadas como marcadores no posicionales en el genoma de referencia, por lo que su coordenada y el "gen más cercano" que reporta la tabla de hits para este marcador **no son interpretables** (ver Limitaciones). La identidad del locus se establece por el ID del marcador, no por su posición.
- **Otras señales:** 462 variantes superan el umbral de Bonferroni ($p < 6.51 \times 10^{-7}$, es decir $0.05 / 76{,}748$), con picos secundarios en los cromosomas VII, VIII, IX, XI y XV.
- **Inflación genómica** ($\lambda_{GC} = 3.103$): el QQ plot muestra una desviación marcada respecto a la diagonal. Este nivel de inflación es esperable en *S. cerevisiae* por su fuerte estructura poblacional clonal y el parentesco críptico entre clados (p. ej., cepas vitivinícolas vs. silvestres), que 10 PCs en un modelo lineal estándar (`--glm`) no corrigen del todo. Por esto, **los valores P de las señales secundarias deben leerse con cautela**; la señal de *CUP1* es tan fuerte que sobrevive a la inflación. El siguiente paso estándar es un Modelo Lineal Mixto (LMM) con matriz de parentesco genético (kinship) para llevar $\lambda_{GC}$ hacia ~1.0.

## Limitaciones

- Los Días 1–2 se validaron con solo 2 cepas; las variantes llamadas en el pipeline **no** alimentan el GWAS, que usa la matriz publicada de 1,011 cepas.
- Con 2 muestras, el llamado conjunto sirve como validación técnica del flujo, no como panel poblacional.
- $\lambda_{GC} = 3.103$ indica estructura poblacional no corregida (ver arriba).
- Los datos de entrada del Día 3 deben descargarse manualmente (ver Requisitos).

## Referencia

Peter, J., De Chiara, M., Friedrich, A. et al. Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature* 556, 339–344 (2018).
