import groovy.json.JsonOutput

process GATKSV_CALLGENOMICDISORDERCNVS {
    tag "${batch}"
    label 'process_medium'

    input:
    tuple val(batch), path(baf), path(baf_index), path(rd), path(rd_index), path(ploidy)

    output:
    tuple val(batch), path("${batch}/${batch}.gatk_sv_gd.tar.gz"), emit: gd_output_tarball
    path 'versions.yml', emit: versions

    script:
    def bafFile = baf.toRealPath()
    def rdFile = rd.toRealPath()
    if (baf_index.toRealPath() != file("${bafFile}.tbi").toRealPath() ||
        rd_index.toRealPath() != file("${rdFile}.tbi").toRealPath()) {
        error "BAF and read-depth indexes do not match the matrices for ${batch}."
    }
    def inputs = params.tool_inputs.call_genomic_disorder_cnvs + [
        'CallGenomicDisorderCNVs.batch'             : batch.toString(),
        'CallGenomicDisorderCNVs.baf_matrix'        : bafFile.toString(),
        'CallGenomicDisorderCNVs.high_res_rd_matrix': rdFile.toString(),
        'CallGenomicDisorderCNVs.ploidy_table'      : ploidy.toRealPath().toString()
    ]
    def inputJson = JsonOutput.prettyPrint(JsonOutput.toJson(inputs))
    def memoryMb = task.memory ? (task.memory.mega * 0.8).intValue() : 3072

    """
    cat > gd_inputs.json <<'EOF_GD_INPUTS'
${inputJson}
EOF_GD_INPUTS
    unset PYTHONHOME PYTHONPATH CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL
    java -Xmx${memoryMb}M -Dconfig.file="${params.cromwell_config}" -jar "${params.cromwell_jar}" \\
        run "${params.gd_call_wdl}" -i gd_inputs.json -p "${params.deps_zip}"

    archive=\$(find cromwell-executions/CallGenomicDisorderCNVs -type f -name '${batch}.gatk_sv_gd.tar.gz' -print -quit)
    test -s "\$archive"
    mkdir -p "${batch}"
    cp "\$archive" "${batch}/${batch}.gatk_sv_gd.tar.gz"
    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    java: \$(java -version 2>&1 | head -n 1 | sed 's/^.*version[[:space:]]*"//; s/".*\$//')
END_VERSIONS
    """

    stub:
    """
    mkdir -p "${batch}"
    touch "${batch}/${batch}.gatk_sv_gd.tar.gz" versions.yml
    """
}
