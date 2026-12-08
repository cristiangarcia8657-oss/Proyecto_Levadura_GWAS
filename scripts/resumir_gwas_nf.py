import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import chi2

archivos = sorted(Path(".").glob("GWAS_*_LMM.assoc.txt"))
resultados = []

for archivo in archivos:
    df = pd.read_csv(archivo, sep=r"\s+")
    p = pd.to_numeric(df["p_wald"], errors="coerce")
    p = p.replace([np.inf, -np.inf], np.nan).dropna()
    p = p[(p > 0) & (p <= 1)]

    n = len(p)
    if n == 0:
        continue

    lambda_gc = np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1)
    umbral = 0.05 / n

    resultados.append({
        "Condicion": archivo.name.replace("GWAS_", "").replace("_LMM.assoc.txt", ""),
        "Marcadores": n,
        "Lambda_GC": round(lambda_gc, 4),
        "Umbral_Bonferroni": umbral,
        "Asociaciones_P_0.05": int((p < 0.05).sum()),
        "Asociaciones_Bonferroni": int((p < umbral).sum())
    })

tabla = pd.DataFrame(resultados)
tabla.to_csv("resumen_7_GWAS.csv", index=False)

print(tabla.to_string(index=False))
print(f"\nCondiciones analizadas: {len(tabla)}")
