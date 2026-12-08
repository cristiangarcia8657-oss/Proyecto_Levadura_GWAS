import pandas as pd
from pathlib import Path

archivo = "data/phenotypes/phenoMatrix_35ConditionsNormalizedByYPD.tab"
fam_archivo = "results/yeast_971_qc.fam"

df = pd.read_csv(archivo, sep="\t", index_col=0)
fam = pd.read_csv(fam_archivo, sep=r"\s+", header=None)

ids = fam.iloc[:, 0].astype(str).tolist()

assert len(ids) == 971
assert len(df.columns) == 35
assert df.index.is_unique

df.index = df.index.astype(str)
df = df.loc[ids]

carpeta = Path("data/phenotypes/gemma")
carpeta.mkdir(parents=True, exist_ok=True)

for condicion in df.columns:
    valores = pd.to_numeric(df[condicion], errors="raise")

    assert len(valores) == 971
    assert valores.notna().all()

    salida = carpeta / f"{condicion}.txt"
    valores.to_csv(salida, index=False, header=False)

print("Condiciones preparadas:", len(df.columns))
print("Individuos por condición:", len(ids))
print("Archivos generados:", len(list(carpeta.glob("*.txt"))))
print("Primeras condiciones:", list(df.columns[:5]))
