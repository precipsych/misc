nextflow.enable.dsl=2

process PREPARE {
    cpus 1
    input:
    path proteins_zip
    path metabolites_zip
    path reference_zip
    path protein_list
    path helper
    path core, stageAs: 'rg_core.py'
    val batch_size
    output:
    path 'inputs', emit: inputs
    path 'batches/*.json', emit: batches
    script:
    """
    PYTHONPATH=. '${params.python}' '${helper}' prepare \
        --proteins '${proteins_zip}' --metabolites '${metabolites_zip}' \
        --reference '${reference_zip}' --protein-list '${protein_list}' \
        --batch-size ${batch_size}
    """
}

process LDSC_BATCH {
    tag "${batch.simpleName}"
    cpus 1
    maxForks params.max_forks
    errorStrategy 'retry'
    maxRetries 1
    maxErrors -1
    input:
    path batch
    path inputs
    path helper
    path core, stageAs: 'rg_core.py'
    val ldsc_revision
    output:
    path "${batch.simpleName}.jsonl"
    script:
    """
    # LDSC source fingerprint: ${ldsc_revision}
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    PYTHONPATH=. '${params.python}' '${helper}' batch --batch '${batch}' --inputs '${inputs}' \
        --ldsc '${params.ldsc}' --ldsc-python '${params.ldsc_python}'
    """
}

process COLLECT {
    cpus 1
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    path batches, stageAs: 'batch_results/*'
    path inputs
    path helper
    path core, stageAs: 'rg_core.py'
    output:
    path 'results/*'
    script:
    """
    PYTHONPATH=. '${params.python}' '${helper}' collect --inputs '${inputs}' --batches batch_results
    """
}

workflow {
    if ((params.batch_size as int) < 1 || (params.max_forks as int) < 1)
        error 'batch_size and max_forks must be positive integers'
    def ldscFile = file(params.ldsc, checkIfExists: true)
    def revision = java.security.MessageDigest.getInstance('SHA-256').digest(ldscFile.bytes).encodeHex().toString()
    def helper = file("${projectDir}/bin/workflow.py", checkIfExists: true)
    def core = file("${projectDir}/../metabolite_protein_rg.py", checkIfExists: true)
    PREPARE(
        file("${params.data_dir}/proteins_munged.zip", checkIfExists: true),
        file("${params.data_dir}/metabo_ldsr_sumstats.zip", checkIfExists: true),
        file("${params.data_dir}/ref_ldsc_eur.zip", checkIfExists: true),
        file(params.protein_list, checkIfExists: true), helper, core, params.batch_size
    )
    LDSC_BATCH(PREPARE.out.batches.flatten(), PREPARE.out.inputs.first(), helper, core, revision)
    COLLECT(LDSC_BATCH.out.collect().map { files -> files.sort { it.name } },
            PREPARE.out.inputs.first(), helper, core)
}
