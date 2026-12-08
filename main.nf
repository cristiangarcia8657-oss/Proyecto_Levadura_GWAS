nextflow.enable.dsl=2

params.outdir = "results"

process RESUMIR_GWAS {
    publishDir params.outdir, mode: 'copy'

    input:
    path gwas_files

    output:
    path "resumen_7_GWAS.csv"

    script:
    """
    python "${projectDir}/scripts/resumir_gwas_nf.py"
    """
}

workflow {
    archivos = Channel
        .fromPath("${projectDir}/output/GWAS_*_LMM.assoc.txt")
        .collect()

    RESUMIR_GWAS(archivos)
}
