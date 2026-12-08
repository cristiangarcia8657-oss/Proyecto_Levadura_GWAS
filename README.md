# Pipeline bioinformático para el análisis de asociación genómica (GWAS) en *Saccharomyces cerevisiae*

## 1. Descripción del proyecto

Este proyecto desarrolla un flujo de trabajo bioinformático para el análisis de variación genética y su asociación con características fenotípicas de diferentes aislados de la levadura *Saccharomyces cerevisiae*.

Se utilizan datos públicos del proyecto 1002 Yeast Genomes, incluyendo una matriz de genotipos y una matriz de crecimiento bajo distintas condiciones de estrés.

El análisis integra control de calidad, reducción de desequilibrio de ligamiento, análisis de componentes principales (PCA), modelos lineales mixtos (LMM) y visualización de resultados.

La automatización de la etapa de resumen estadístico se implementa mediante Nextflow.

## 2. Objetivo general

Desarrollar un flujo bioinformático reproducible que permita analizar la variación genética de aislados de *Saccharomyces cerevisiae* e identificar posibles asociaciones entre marcadores genéticos y respuestas fenotípicas bajo diferentes condiciones experimentales.

## 3. Datos utilizados

Se utilizaron los siguientes conjuntos de datos:

- `1011GWASMatrix.tar.gz`: matriz de genotipos de 1,011 aislados.
- `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`: matriz fenotípica con 35 condiciones experimentales y 971 aislados.

### Características de los datos

| Característica | Resultado |
|---|---:|
| Aislados genotípicos originales | 1,011 |
| Aislados fenotípicos | 971 |
| Aislados coincidentes | 971 |
| Marcadores originales | 83,794 |
| Marcadores después de QC | 82,509 |
| Condiciones fenotípicas disponibles | 35 |
| Condiciones GWAS completadas | 7 |

Los fenotipos representan crecimiento relativo normalizado respecto al medio YPD.

## 4. Metodología

### 4.1 Integración de datos

Se identificaron los 971 aislados presentes tanto en la matriz genotípica como en la fenotípica. Se excluyeron los 40 aislados genotípicos sin información fenotípica correspondiente.

### 4.2 Control de calidad genético

Se utilizó PLINK 1.9 para filtrar variantes con:

- Frecuencia alélica menor a 0.05.
- Proporción de datos faltantes superior a 0.05.

Después del filtrado se conservaron 82,509 marcadores y 971 individuos.

### 4.3 Desequilibrio de ligamiento

Se aplicó el procedimiento de poda de LD mediante:

`--indep-pairwise 50 5 0.2`

Se obtuvieron 9,427 marcadores para el análisis de componentes principales.

### 4.4 Análisis de componentes principales

Se calcularon 10 componentes principales mediante PLINK.

Los dos primeros componentes explicaron aproximadamente:

- PC1: 32.96 % de la variación.
- PC2: 12.48 % de la variación.
- Variación acumulada: 45.44 %.

Se generó la figura `PCA_levadura.png`.

### 4.5 Matriz de parentesco

Se utilizó GEMMA para generar una matriz de parentesco entre los 971 aislados.

Se verificó que la matriz tuviera dimensiones de 971 × 971, valores finitos, simetría y autovalores no negativos dentro de la precisión numérica.

### 4.6 Análisis GWAS

Se utilizó GEMMA con un modelo lineal mixto (LMM), incorporando:

- Matriz de parentesco.
- Intercepto.
- Diez componentes principales como covariables.

Se completaron siete análisis:

1. YPACETATE
2. YPD14
3. YPD40
4. YPD42
5. YPD6AU
6. YPDANISO10
7. YPDANISO20

Cada análisis evaluó 82,509 marcadores.

### 4.7 Control estadístico

Se calculó el factor de inflación genómica Lambda GC y se aplicó la corrección de Bonferroni:

`0.05 / número de marcadores evaluados`

También se contabilizaron las asociaciones nominales con P menor a 0.05.

### 4.8 Automatización con Nextflow

Se implementó un flujo con Nextflow DSL2 para localizar los resultados GWAS disponibles y ejecutar automáticamente el resumen estadístico comparativo.

El proceso `RESUMIR_GWAS` genera el archivo:

`results/resumen_7_GWAS.csv`

Este flujo automatiza la etapa de resumen, no la ejecución completa de los análisis GWAS.

## 5. Resultados

### 5.1 Resumen comparativo

| Condición | Lambda GC | P < 0.05 | Bonferroni |
|---|---:|---:|---:|
| YPACETATE | 0.9677 | 4,076 | 0 |
| YPD14 | 0.9633 | 3,882 | 0 |
| YPD40 | 0.9780 | 4,065 | 1 |
| YPD42 | 0.9724 | 4,087 | 0 |
| YPD6AU | 0.9238 | 3,617 | 1 |
| YPDANISO10 | 0.9103 | 3,562 | 3 |
| YPDANISO20 | 0.8893 | 3,595 | 0 |

### 5.2 Interpretación

Los valores de Lambda GC se encuentran entre 0.8893 y 0.9780, próximos a 1. Esto indica que no se observa una inflación estadística generalizada importante en los resultados obtenidos; algunos valores inferiores a 1 pueden reflejar una calibración ligeramente conservadora.

Las asociaciones nominales con P menor a 0.05 son numerosas, pero la mayoría no supera la corrección de Bonferroni.

Se identificaron cinco asociaciones que superaron el umbral de Bonferroni entre las siete condiciones evaluadas. Estas asociaciones deben considerarse resultados candidatos y requieren validación adicional.

En YPACETATE, ninguna asociación superó el umbral de Bonferroni.

## 6. Visualizaciones

Las siguientes figuras se encuentran en el directorio `results/`:

- `PCA_levadura.png`: distribución de los aislados según los dos primeros componentes principales.
- `Manhattan_YPACETATE.png`: distribución de los valores de asociación GWAS por cromosoma.
- `QQ_YPACETATE.png`: comparación entre valores P observados y esperados.

## 7. Herramientas y tecnologías

- Nextflow 26.10.7
- PLINK 1.9
- GEMMA 0.98.5
- Python 3.14
- pandas
- NumPy
- Matplotlib
- SciPy
- FastQC
- fastp
- BWA
- SAMtools
- BCFtools

FastQC, fastp, BWA, SAMtools y BCFtools se instalaron como herramientas disponibles para el procesamiento de secuencias. La ejecución poblacional de GWAS descrita en este proyecto utiliza la matriz genotípica precomputada.

## 8. Estructura del proyecto

```text
Proyecto_Levadura/
├── data/
│   ├── raw/
│   ├── reference/
│   ├── genotypes/
│   └── phenotypes/
│       ├── gemma/
│       └── plink/
├── docs/
├── output/
├── results/
├── scripts/
│   ├── ejecutar_gwas_gemma.py
│   ├── graficar_gwas.py
│   ├── graficar_pca.py
│   ├── preparar_gwas.py
│   ├── preparar_fenotipos_gemma.py
│   ├── resumir_gwas.py
│   └── resumir_gwas_nf.py
├── work/
├── main.nf
└── README.md
```

## 9. Requisitos e instrucciones de ejecución

Se requiere tener instalados Nextflow, Java, Python, PLINK y GEMMA.

Activar el entorno de Python:

```bash
source .venv/bin/activate
```

Ejecutar el flujo de resumen con Nextflow:

```bash
nextflow run main.nf
```

El flujo utiliza los archivos GWAS existentes en `output/` y publica la tabla comparativa en `results/resumen_7_GWAS.csv`.

Para volver a generar la tabla directamente con Python:

```bash
python scripts/resumir_gwas.py
```

## 10. Limitaciones

- Aunque se dispone de 35 condiciones fenotípicas, se completaron siete análisis GWAS dentro del tiempo disponible.
- Los resultados de las otras 28 condiciones no se consideran análisis terminados.
- El análisis poblacional utiliza una matriz de genotipos precomputada y no variantes llamadas de novo a partir de todos los FASTQ.
- No se realizó validación experimental de las asociaciones detectadas.
- Las asociaciones candidatas requieren anotación funcional y estudios adicionales.
- El flujo Nextflow implementado automatiza el resumen de los resultados disponibles, no todas las etapas del procesamiento genómico.

## 11. Conclusiones

Se desarrolló un flujo de trabajo bioinformático para analizar datos genotípicos y fenotípicos de 971 aislados de *Saccharomyces cerevisiae*.

El control de calidad permitió conservar 82,509 marcadores genéticos. El análisis PCA permitió explorar la estructura poblacional y la matriz de parentesco proporcionó información para controlar relaciones genéticas entre individuos.

Se completaron siete análisis GWAS mediante modelos lineales mixtos con GEMMA, incorporando diez componentes principales como covariables.

La comparación estadística permitió identificar cinco asociaciones candidatas que superaron el umbral de Bonferroni. Finalmente, se implementó un flujo con Nextflow para automatizar la generación del resumen comparativo.

El proyecto demuestra la integración de herramientas bioinformáticas, análisis estadístico y automatización de procesos para estudiar asociaciones genotipo-fenotipo en levaduras.

## 12. Fuente de datos

Proyecto 1002 Yeast Genomes / estudio de 1,011 aislados de *Saccharomyces cerevisiae*.

Los archivos de genotipos y fenotipos utilizados corresponden a los recursos públicos `1011GWASMatrix.tar.gz` y `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`.
