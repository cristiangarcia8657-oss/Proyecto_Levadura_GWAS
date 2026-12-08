import subprocess
from pathlib import Path

carpeta_fenotipos = Path("data/phenotypes/gemma")
archivo_genotipos = Path("results/yeast_971_qc")
archivo_parentesco = Path("output/yeast_971.cXX.txt")
archivo_covariables = Path("results/yeast_971_covariables_gemma.txt")

fenotipos = sorted(carpeta_fenotipos.glob("*.txt"))

if len(fenotipos) != 35:
    raise SystemExit(f"Error: se esperaban 35 fenotipos y se encontraron {len(fenotipos)}")

for archivo in [
    Path(str(archivo_genotipos) + ".bed"),
    Path(str(archivo_genotipos) + ".bim"),
    Path(str(archivo_genotipos) + ".fam"),
    archivo_parentesco,
    archivo_covariables
]:
    if not archivo.exists():
        raise SystemExit(f"No se encuentra el archivo necesario: {archivo}")

Path("output").mkdir(exist_ok=True)

print(f"Se ejecutarán {len(fenotipos)} análisis GWAS con GEMMA.")

for i, fenotipo in enumerate(fenotipos, start=1):
    condicion = fenotipo.stem
    nombre_salida = f"GWAS_{condicion}_LMM"

    comando = [
        "gemma",
        "-bfile", str(archivo_genotipos),
        "-k", str(archivo_parentesco),
        "-lmm", "4",
        "-p", str(fenotipo),
        "-c", str(archivo_covariables),
        "-o", nombre_salida
    ]

    print(f"\n[{i}/35] Analizando: {condicion}", flush=True)

    resultado = subprocess.run(comando)

    if resultado.returncode != 0:
        raise SystemExit(
            f"Error en {condicion}. Código de salida: {resultado.returncode}"
        )

    archivo_resultado = Path("output") / f"{nombre_salida}.assoc.txt"

    if not archivo_resultado.exists():
        raise SystemExit(f"No se generó el resultado esperado: {archivo_resultado}")

    print(f"Terminado: {archivo_resultado}", flush=True)

print("\nProceso finalizado.")
print("Análisis completados:", len(fenotipos))
