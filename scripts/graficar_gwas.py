import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import chi2

archivo = "output/GWAS_YPACETATE_PC1_PC10.assoc.txt"
df = pd.read_csv(archivo, sep=r"\s+")

df = df.dropna(subset=["chr", "ps", "p_wald"]).copy()
df["chr"] = df["chr"].astype(int)
df["ps"] = df["ps"].astype(int)
df = df[(df["p_wald"] > 0) & (df["p_wald"] <= 1)].copy()

# Lambda GC
chi = chi2.isf(df["p_wald"], df=1)
lambda_gc = np.median(chi) / chi2.ppf(0.5, df=1)

# Manhattan
df = df.sort_values(["chr", "ps"])
chromosomes = sorted(df["chr"].unique())

offset = 0
ticks = []
labels = []

plt.figure(figsize=(15, 6))

for i, chrom in enumerate(chromosomes):
    subset = df[df["chr"] == chrom].copy()
    x = subset["ps"] + offset

    plt.scatter(
        x,
        -np.log10(subset["p_wald"]),
        s=5,
        alpha=0.7
    )

    ticks.append((x.min() + x.max()) / 2)
    labels.append(str(chrom))
    offset = x.max()

plt.axhline(
    -np.log10(0.05 / len(df)),
    linestyle="--",
    color="red",
    label="Umbral Bonferroni"
)

plt.xticks(ticks, labels)
plt.xlabel("Cromosoma")
plt.ylabel("-log10(P)")
plt.title("GWAS YPACETATE - GEMMA LMM con 10 PC")
plt.legend()
plt.tight_layout()
plt.savefig("results/Manhattan_YPACETATE.png", dpi=300)
plt.close()

# Q-Q plot
p = np.sort(df["p_wald"].to_numpy())
n = len(p)

esperados = -np.log10((np.arange(1, n + 1) - 0.5) / n)
observados = -np.log10(p)

plt.figure(figsize=(7, 7))
plt.scatter(esperados, observados, s=8, alpha=0.6)

limite = max(esperados.max(), observados.max())
plt.plot([0, limite], [0, limite], "--", color="red")

plt.xlabel("Valores esperados -log10(P)")
plt.ylabel("Valores observados -log10(P)")
plt.title(f"Q-Q plot YPACETATE | Lambda GC = {lambda_gc:.4f}")
plt.tight_layout()
plt.savefig("results/QQ_YPACETATE.png", dpi=300)
plt.close()

print("Gráficas generadas:")
print("results/Manhattan_YPACETATE.png")
print("results/QQ_YPACETATE.png")
print("Lambda GC:", round(lambda_gc, 4))
