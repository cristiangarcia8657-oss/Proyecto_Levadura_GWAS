
import pandas as pd
import matplotlib.pyplot as plt

# Cargar resultados de PLINK
pca = pd.read_csv(
    "results/yeast_971_pca.eigenvec",
    sep=r"\s+",
    header=None
)

# Asignar nombres a las columnas
columnas = ["FID", "IID"] + [f"PC{i}" for i in range(1, 11)]
pca.columns = columnas

# Cargar valores propios
eigenval = pd.read_csv(
    "results/yeast_971_pca.eigenval",
    header=None
)[0]

# Calcular porcentaje de varianza explicada
varianza = eigenval / eigenval.sum() * 100

# Crear gráfica PCA
plt.figure(figsize=(10, 7))
plt.scatter(
    pca["PC1"],
    pca["PC2"],
    alpha=0.65,
    s=25
)

plt.xlabel(f"PC1 ({varianza.iloc[0]:.2f}% varianza)")
plt.ylabel(f"PC2 ({varianza.iloc[1]:.2f}% varianza)")
plt.title("Análisis de Componentes Principales (PCA)\n971 aislamientos de Saccharomyces cerevisiae")
plt.grid(alpha=0.25)
plt.tight_layout()

# Guardar gráfica
plt.savefig("results/PCA_levadura.png", dpi=300)
plt.show()

print("Gráfica PCA guardada en results/PCA_levadura.png")
print(f"Varianza explicada por PC1: {varianza.iloc[0]:.2f}%")
print(f"Varianza explicada por PC2: {varianza.iloc[1]:.2f}%")
print(f"Varianza acumulada PC1 y PC2: {varianza.iloc[:2].sum():.2f}%")
