process FILTER_GENOTYPEBATCH_INPUTS {
    tag "${batch_name}"
    label 'process_single'

    container "${workflow.containerEngine == 'singularity'
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/47/474a5ea8dc03366b04df884d89aeacc4f8e6d1ad92266888e7a8e7958d07cde8/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:0a3fa2654b52006f'}"

    input:
    tuple val(batch_name), path(keep_samples), path(rd_file), path(pe_file), path(sr_file), path(median_coverage), path(ploidy_table)

    output:
    tuple val(batch_name), path("${batch_name}.genotype_inputs.rd.txt.gz"), emit: rd_file
    tuple val(batch_name), path("${batch_name}.genotype_inputs.rd.txt.gz.tbi"), emit: rd_file_index
    tuple val(batch_name), path("${batch_name}.genotype_inputs.pe.txt.gz"), emit: pe_file
    tuple val(batch_name), path("${batch_name}.genotype_inputs.pe.txt.gz.tbi"), emit: pe_file_index
    tuple val(batch_name), path("${batch_name}.genotype_inputs.sr.txt.gz"), emit: sr_file
    tuple val(batch_name), path("${batch_name}.genotype_inputs.sr.txt.gz.tbi"), emit: sr_file_index
    tuple val(batch_name), path("${batch_name}.genotype_inputs.median_coverage.tsv"), emit: median_coverage
    tuple val(batch_name), path("${batch_name}.genotype_inputs.ploidy.tsv"), emit: ploidy_table
    path "versions.yml", emit: versions

    script:
    """
    set -euo pipefail

    stream_file() {
        if [[ "\$1" == *.gz ]]; then
            gzip -dc "\$1"
        else
            cat "\$1"
        fi
    }

    awk 'NF { print \$1 }' ${keep_samples} | sort -u > keep.samples
    expected_samples=\$(wc -l < keep.samples)
    if [[ "\${expected_samples}" -eq 0 ]]; then
        echo "ERROR: no samples found in ${keep_samples}" >&2
        exit 1
    fi

    stream_file "${rd_file}" | awk '
        BEGIN { FS=OFS="\\t" }
        NR==FNR { keep[\$1]=1; next }
        /^#/ {
            n=0
            for (i=1; i<=3; i++) cols[++n]=i
            for (i=4; i<=NF; i++) {
                if (\$i in keep) cols[++n]=i
            }
            if (n-3 == 0) {
                print "ERROR: no retained samples found in RD header" > "/dev/stderr"
                exit 1
            }
        }
        {
            for (i=1; i<=n; i++) {
                printf "%s%s", \$cols[i], (i<n ? OFS : ORS)
            }
        }
    ' keep.samples - | bgzip -c > ${batch_name}.genotype_inputs.rd.txt.gz
    tabix -f -s 1 -b 2 -e 3 ${batch_name}.genotype_inputs.rd.txt.gz

    stream_file "${pe_file}" | awk '
        BEGIN { FS=OFS="\\t" }
        NR==FNR { keep[\$1]=1; next }
        /^#/ { print; next }
        (\$7 in keep) { print }
    ' keep.samples - | bgzip -c > ${batch_name}.genotype_inputs.pe.txt.gz
    tabix -f -s 1 -b 2 -e 2 ${batch_name}.genotype_inputs.pe.txt.gz

    stream_file "${sr_file}" | awk '
        BEGIN { FS=OFS="\\t" }
        NR==FNR { keep[\$1]=1; next }
        /^#/ { print; next }
        (\$5 in keep) { print }
    ' keep.samples - | bgzip -c > ${batch_name}.genotype_inputs.sr.txt.gz
    tabix -f -s 1 -b 2 -e 2 ${batch_name}.genotype_inputs.sr.txt.gz

    stream_file "${median_coverage}" | awk '
        BEGIN { FS=OFS="\\t" }
        NR==FNR { keep[\$1]=1; next }
        FNR==1 {
            n=0
            for (i=1; i<=NF; i++) {
                if (\$i in keep) cols[++n]=i
            }
            if (n == 0) {
                print "ERROR: no retained samples found in median coverage header" > "/dev/stderr"
                exit 1
            }
        }
        {
            for (i=1; i<=n; i++) {
                printf "%s%s", \$cols[i], (i<n ? OFS : ORS)
            }
        }
    ' keep.samples - > ${batch_name}.genotype_inputs.median_coverage.tsv

    awk '
        BEGIN { FS=OFS="\\t" }
        NR==FNR { keep[\$1]=1; next }
        FNR==1 || (\$1 in keep) { print }
    ' keep.samples ${ploidy_table} > ${batch_name}.genotype_inputs.ploidy.tsv

    set +o pipefail
    rd_samples=\$(gzip -dc ${batch_name}.genotype_inputs.rd.txt.gz | awk 'BEGIN { FS="\\t" } /^#/ { print NF - 3; exit }')
    set -o pipefail
    median_samples=\$(awk 'BEGIN { FS="\\t" } NR==1 { print NF; exit }' ${batch_name}.genotype_inputs.median_coverage.tsv)
    ploidy_samples=\$(awk 'NR > 1 { n++ } END { print n + 0 }' ${batch_name}.genotype_inputs.ploidy.tsv)

    if [[ "\${rd_samples}" -ne "\${expected_samples}" || "\${median_samples}" -ne "\${expected_samples}" || "\${ploidy_samples}" -ne "\${expected_samples}" ]]; then
        echo "ERROR: retained sample counts do not match keep list: keep=\${expected_samples}, rd=\${rd_samples}, median=\${median_samples}, ploidy=\${ploidy_samples}" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    htslib: \$(tabix --version 2>&1 | sed -n 's/^tabix (htslib) //p' | head -n 1)
END_VERSIONS
    """

    stub:
    """
    touch ${batch_name}.genotype_inputs.rd.txt.gz
    touch ${batch_name}.genotype_inputs.rd.txt.gz.tbi
    touch ${batch_name}.genotype_inputs.pe.txt.gz
    touch ${batch_name}.genotype_inputs.pe.txt.gz.tbi
    touch ${batch_name}.genotype_inputs.sr.txt.gz
    touch ${batch_name}.genotype_inputs.sr.txt.gz.tbi
    touch ${batch_name}.genotype_inputs.median_coverage.tsv
    touch ${batch_name}.genotype_inputs.ploidy.tsv

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    htslib: "stub"
END_VERSIONS
    """
}
