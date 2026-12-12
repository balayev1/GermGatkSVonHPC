import groovy.json.JsonOutput

process GATKSV_VISUALIZECNVS {
    tag "${cohort}"
    label 'process_medium'

    input:
    tuple val(cohort), path(vcf), path(rd_files, arity: '1..*'), path(rd_indexes, arity: '1..*'), path(median_files, arity: '1..*'), path(ped_file)

    output:
    tuple val(cohort), path("${cohort}/${cohort}_rd_plots.tar.gz"), emit: rdtest_plots
    path 'versions.yml', emit: versions

    script:
    if (rd_files.size() != rd_indexes.size() || rd_files.size() != median_files.size()) {
        error "VisualizeCnvs needs one read-depth index and median-coverage file per batch for ${cohort}."
    }
    def rdPaths = rd_files.collect { it.toRealPath() }
    rdPaths.eachWithIndex { rd, i ->
        if (file("${rd}.tbi", checkIfExists: true).toRealPath() != rd_indexes[i].toRealPath()) {
            error "Read-depth index does not match ${rd} for ${cohort}."
        }
    }
    def inputs = [
        'VisualizeCnvs.vcf_or_bed'        : vcf.toRealPath().toString(),
        'VisualizeCnvs.prefix'            : cohort.toString(),
        'VisualizeCnvs.rd_files'          : rdPaths.collect { it.toString() },
        'VisualizeCnvs.median_files'      : median_files.collect { it.toRealPath().toString() },
        'VisualizeCnvs.ped_file'          : ped_file.toRealPath().toString(),
        'VisualizeCnvs.min_size'          : params.visualize_cnvs_min_size as Integer,
        'VisualizeCnvs.flags'             : params.visualize_cnvs_flags,
        'VisualizeCnvs.sv_pipeline_docker': params.sv_pipeline_docker
    ]
    def inputJson = JsonOutput.prettyPrint(JsonOutput.toJson(inputs))
    def memoryMb = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    cat > visualize_cnvs_inputs.json <<'EOF_VISUALIZE_INPUTS'
${inputJson}
EOF_VISUALIZE_INPUTS
    unset PYTHONHOME PYTHONPATH CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL
    java -Xmx${memoryMb}M -Dconfig.file="${params.cromwell_config}" -jar "${params.cromwell_jar}" \\
        run "${params.visualizecnvs_wdl}" -i visualize_cnvs_inputs.json -p "${params.deps_zip}"

    archive=\$(find cromwell-executions/VisualizeCnvs -type f -name '${cohort}_rd_plots.tar.gz' -print -quit)
    test -s "\$archive"
    mkdir -p "${cohort}"
    cp "\$archive" "${cohort}/"
    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    java: \$(java -version 2>&1 | head -n 1 | sed 's/^.*version[[:space:]]*"[[:space:]]*//; s/".*\$//')
END_VERSIONS
    """

    stub:
    """
    mkdir -p "${cohort}"
    touch "${cohort}/${cohort}_rd_plots.tar.gz" versions.yml
    """
}
