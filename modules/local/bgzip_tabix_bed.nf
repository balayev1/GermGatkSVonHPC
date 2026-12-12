process BGZIP_TABIX_BED {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine == 'singularity'
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/47/474a5ea8dc03366b04df884d89aeacc4f8e6d1ad92266888e7a8e7958d07cde8/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:0a3fa2654b52006f'}"

    input:
    tuple val(meta), path(bed)

    output:
    tuple val(meta), path("${prefix}.bed.gz"), path("${prefix}.bed.gz.tbi"), emit: indexed
    tuple val("${task.process}"), val('htslib'), eval("tabix --version 2>&1 | sed -n 's/^tabix (htslib) //p' | head -n 1"), topic: versions, emit: versions_htslib

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.indexed"
    """
    bgzip -c ${bed} > ${prefix}.bed.gz
    tabix -p bed ${prefix}.bed.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.indexed"
    """
    touch ${prefix}.bed.gz
    touch ${prefix}.bed.gz.tbi
    """
}
