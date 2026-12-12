import groovy.json.JsonOutput

process GATKSV_INTEGRATEGDVCF {
    tag "${cohort}"
    label 'process_medium'

    input:
    tuple val(cohort), path(filtered_vcf), path(filtered_index), path(gd_tarballs, arity: '1..*'), path(ploidy_tables, arity: '1..*')

    output:
    tuple val(cohort), path("${cohort}/${cohort}.integrate_gd.vcf.gz"), emit: vcf
    tuple val(cohort), path("${cohort}/${cohort}.integrate_gd.vcf.gz.tbi"), emit: index
    path 'versions.yml', emit: versions

    script:
    def inputs = params.tool_inputs.integrate_gd_vcf + [
        'IntegrateGDVcf.prefix'            : cohort.toString(),
        'IntegrateGDVcf.vcf'               : filtered_vcf.toRealPath().toString(),
        'IntegrateGDVcf.vcf_index'         : filtered_index.toRealPath().toString(),
        'IntegrateGDVcf.gd_output_tarballs': gd_tarballs.collect { it.toRealPath().toString() },
        'IntegrateGDVcf.ploidy_tables'     : ploidy_tables.collect { it.toRealPath().toString() }
    ]
    def inputJson = JsonOutput.prettyPrint(JsonOutput.toJson(inputs))
    def memoryMb = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    cat > integrate_gd_inputs.json <<'EOF_INTEGRATE_INPUTS'
${inputJson}
EOF_INTEGRATE_INPUTS
    unset PYTHONHOME PYTHONPATH CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL
    java -Xmx${memoryMb}M -Dconfig.file="${params.cromwell_config}" -jar "${params.cromwell_jar}" \\
        run "${params.gd_integrate_wdl}" -i integrate_gd_inputs.json -p "${params.deps_zip}"

    merged=\$(find cromwell-executions/IntegrateGDVcf -type f -name '${cohort}.integrate_gd.vcf.gz' -print -quit)
    test -s "\$merged"
    test -s "\$merged.tbi"
    mkdir -p "${cohort}"
    cp "\$merged" "\$merged.tbi" "${cohort}/"
    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    java: \$(java -version 2>&1 | head -n 1 | sed 's/^.*version[[:space:]]*"//; s/".*\$//')
END_VERSIONS
    """

    stub:
    """
    mkdir -p "${cohort}"
    touch "${cohort}/${cohort}.integrate_gd.vcf.gz" "${cohort}/${cohort}.integrate_gd.vcf.gz.tbi" versions.yml
    """
}
