process BEDTOOLS_MERGE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    tuple val(meta), path(bed)

    output:
    tuple val(meta), path('*.bed'), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | sed -e 's/bedtools v//g'"), topic: versions, emit: versions_bedtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def include_columns = task.ext.include_columns ?: false
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    merge_args="${args}"
    if [[ "${include_columns}" == "true" ]]; then
        n_cols=\$(awk 'BEGIN { max = 0 } !/^#/ && NF > max { max = NF } END { print max }' ${bed})
        if [[ "\${n_cols}" -gt 3 ]]; then
            cols=\$(seq -s, 4 "\${n_cols}")
            ops=\$(awk -v n="\$((n_cols - 3))" 'BEGIN { for (i = 1; i <= n; i++) printf "%s%s", (i > 1 ? "," : ""), "distinct" }')
            merge_args="\${merge_args} -c \${cols} -o \${ops}"
        fi
    fi

    bedtools \\
        merge \\
        -i ${bed} \\
        \${merge_args} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed
    """
}
