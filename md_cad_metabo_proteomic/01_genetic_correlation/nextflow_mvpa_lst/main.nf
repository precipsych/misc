nextflow.enable.dsl=2

include { PREPARE; LDSC_PAIR; COLLECT } from './modules'

workflow {
    def settings = [
        existing_root: params.existing_root,
        traits_dir: params.traits_dir,
        proteins_dir: params.proteins_dir,
        metabolites_dir: params.metabolites_dir,
        python: params.python,
        ldsc_python: params.ldsc_python,
        ldsc: params.ldsc,
        ref_ld_chr: params.ref_ld_chr,
        w_ld_chr: params.w_ld_chr ?: params.ref_ld_chr,
        runtime_tag: params.runtime_tag
    ]
    settings.each { key, raw ->
        if (!raw) error "Required parameter: --${key}"
        if (raw.toString() =~ /[\s,'"]/) error "No whitespace, commas or quotes allowed in --${key}"
        if (key != 'python' && key != 'runtime_tag' && !raw.toString().startsWith('/'))
            error "--${key} must be an absolute path"
    }
    if ((params.max_forks as int) < 1) error '--max_forks must be positive'
    def oldFiles = [
        'protein_selection_901/proteins_901.txt', 'ldsc_screening/protein_trait_rg_fdr.csv',
        'rg/rg_physact_metabo.csv', 'rg/pvalue_physact_metabo.csv',
        'rg/rg_physact_cvd_.csv', 'rg/pvalue_physact_cvd.csv'
    ].collect { file("${settings.existing_root}/${it}", checkIfExists: true) }
    def names = oldFiles[0].readLines()
    if (names.size() != 901 || names.toSet().size() != 901 || names.any { !it.trim() })
        error 'Expected 901 unique nonempty protein names'
    def proteins = names.collect { file("${settings.proteins_dir}/${it}_munged.sumstats.gz", checkIfExists: true) }
    def metabolites = files("${settings.metabolites_dir}/*.full.LDSR.sumstats.gz", checkIfExists: true)
        .findAll { !it.name.startsWith('._') }.sort { it.name }
    def traits = ['BMI', 'CAD', 'MD', 'PhysAct', 'Sedentary', 'T2D'].collect {
        file("${settings.traits_dir}/${it}_munged.sumstats.gz", checkIfExists: true)
    } + ['MVPA', 'LST'].collect {
        file("${settings.traits_dir}/mvpa/${it}.sumstats.gz", checkIfExists: true)
    }
    def references = []
    for (chrom in 1..22) {
        references.add(file("${settings.ref_ld_chr}${chrom}.l2.ldscore.gz", checkIfExists: true))
        references.add(file("${settings.ref_ld_chr}${chrom}.l2.M_5_50", checkIfExists: true))
        references.add(file("${settings.w_ld_chr}${chrom}.l2.ldscore.gz", checkIfExists: true))
    }
    def ldsc = file(settings.ldsc, checkIfExists: true)
    def digest = java.security.MessageDigest.getInstance('SHA-256')
    digest.update(ldsc.bytes)
    files("${ldsc.parent}/ldscore/*.py", checkIfExists: true).sort { it.name }.each { digest.update(it.bytes) }
    def referenceIdentity = [
        source_hash: digest.digest().encodeHex().toString(),
        files: references.unique().collect { ref ->
            [ref.toString(), java.nio.file.Files.size(ref), java.nio.file.Files.getLastModifiedTime(ref).toMillis()]
        }
    ]
    def helper = file("${projectDir}/workflow_mvpa_lst.py", checkIfExists: true)
    def runner = file("${projectDir}/../extend_rg_mvpa_lst.py", checkIfExists: true)
    def core = file("${settings.existing_root}/ldsc_screening/metabolite_protein_rg.py", checkIfExists: true)
    PREPARE(proteins, metabolites, traits, oldFiles + [core], helper, runner, settings, referenceIdentity)
    LDSC_PAIR(PREPARE.out.jobs.flatten(), helper, runner, core, settings, referenceIdentity)
    COLLECT(LDSC_PAIR.out.collect().map { result -> result.sort { it.name } },
            PREPARE.out.manifest, oldFiles, helper, runner, core, settings)
}
