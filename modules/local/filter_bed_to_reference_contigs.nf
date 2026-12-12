process FILTER_BED_TO_REFERENCE_CONTIGS {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    tuple val(meta), path(bed)
    path reference_index

    output:
    tuple val(meta), path("${prefix}.bed"), emit: filtered

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.reference_contigs"
    """
    if [[ "${bed}" == *.gz ]]; then
        gzip -cd "${bed}"
    else
        cat "${bed}"
    fi | awk '
        NR==FNR {
            if (\$1 == "@SQ") {
                for (i = 1; i <= NF; i++) {
                    if (\$i ~ /^SN:/) {
                        contig = \$i
                        sub(/^SN:/, "", contig)
                        keep[contig] = 1
                    }
                }
            } else if (\$1 !~ /^@/) {
                keep[\$1] = 1
            }
            next
        }
        /^#/ || (\$1 in keep)
    ' "${reference_index}" - > ${prefix}.bed
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.reference_contigs"
    """
    touch ${prefix}.bed
    """
}
