process PREPARE {
    cpus 1
    input:
    path protein_files, stageAs: 'protein_inputs/*'
    path metabolite_files, stageAs: 'metabolite_inputs/*'
    path trait_files, stageAs: 'trait_inputs/*'
    path existing_files, stageAs: 'existing_inputs/*'
    path helper
    path runner
    val settings
    val reference_identity
    output:
    path 'jobs/*.json', emit: jobs
    path 'manifest.json', emit: manifest
    script:
    """
    PYTHONPATH=. '${settings.python}' '${helper}' prepare \
      --existing-root '${settings.existing_root}' --traits-dir '${settings.traits_dir}' \
      --proteins-dir '${settings.proteins_dir}' --metabolites-dir '${settings.metabolites_dir}' \
      --ldsc '${settings.ldsc}' --ldsc-python '${settings.ldsc_python}' \
      --ref-ld-chr '${settings.ref_ld_chr}' --w-ld-chr '${settings.w_ld_chr}'
    """
}

process LDSC_PAIR {
    tag "${job.simpleName}"
    cpus 1
    memory '4 GB'
    maxForks params.max_forks
    errorStrategy 'retry'
    maxRetries 1
    maxErrors -1
    input:
    path job
    path helper
    path runner
    path core
    val settings
    val reference_identity
    output:
    path "result_${job.simpleName}.json"
    script:
    """
    PYTHONPATH=. '${settings.python}' '${helper}' pair --job '${job}' \
      --existing-root '${settings.existing_root}' --ldsc '${settings.ldsc}' \
      --ldsc-python '${settings.ldsc_python}' --ref-ld-chr '${settings.ref_ld_chr}' \
      --w-ld-chr '${settings.w_ld_chr}'
    """
}

process COLLECT {
    cpus 1
    publishDir params.outdir, mode: 'copy', overwrite: true, saveAs: { name -> name.tokenize('/').last() }
    input:
    path result_files, stageAs: 'pair_results/*'
    path manifest
    path existing_files, stageAs: 'existing_inputs/*'
    path helper
    path runner
    path core
    val settings
    output:
    path 'results/*'
    script:
    """
    PYTHONPATH=. '${settings.python}' '${helper}' collect --manifest '${manifest}' --results pair_results
    """
}
