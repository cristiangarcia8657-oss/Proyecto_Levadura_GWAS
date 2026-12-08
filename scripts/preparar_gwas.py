
import pandas as pd
from pathlib import Path

# Rutas
archivo_fenotipos = Path(
    "data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab"
)
archivo_pca = Path("results/yeast_971_pca.eigenvec")
directorio_salida = Path("data/phenotypes/plink")

directorio_salida.mkdir(parents=True, exist_ok=True)

# Leer fenotipos
df = pd.read_csv(archivo_fenotipos, sep="\t", index_col=0)
df.index = df.index.astype(str)

# Leer componentes principales
pca = pd.read_csv(archivo_pca, sep=r"\s+", header=None)

pca.columns = ["FID", "IID"] + [
    f"PC{i}" for i in range(1, 11)
]

# Preparar covariables: primeros cinco componentes
covar = pca[["FID", "IID", "PC1", "PC2", "PC3", "PC4", "PC5"]]
covar.to_csv(
    "results/yeast_971_covariables.txt",
    sep="\t",
    index=False
)

# Crear un archivo de fenotipo para cada condición
for condicion in df.columns:
    salida = pd.DataFrame({
        "FID": df.index,
        "IID": df.index,
        "PHENO": pd.to_numeric(df[condicion])
    })

    salida.to_csv(
        directorio_salida / f"{condicion}.pheno",
        sep="\t",
        index=False
    )

print("Preparación de GWAS completada.")
print("Número de condiciones:", len(df.columns))
print("Número de muestras:", len(df))
print("Covariables PCA: 5 componentes")
print("Archivos guardados en:", directorio_salida)
