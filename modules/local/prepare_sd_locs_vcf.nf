#!/usr/bin/env nextflow

process PREPARE_SD_LOCS_VCF {
    tag "sd_locs_vcf"
    label 'process_single'

    input:
    path(sd_locs_vcf)
    path(reference_dict)

    output:
    path("sd_locs.prepared.vcf"), emit: vcf
    path("versions.yml"), emit: versions

    script:
    def sd_locs_vcf_path = sd_locs_vcf.toRealPath().toString()

    """
    if [[ "${sd_locs_vcf_path}" == *.gz ]]; then
        gzip -cd "${sd_locs_vcf_path}"
    else
        cat "${sd_locs_vcf_path}"
    fi | awk -v dict="${reference_dict}" '
        BEGIN {
            FS = OFS = "\t"
            while ((getline line < dict) > 0) {
                if (line ~ /^@SQ/) {
                    n = split(line, fields, "\t")
                    for (i = 1; i <= n; i++) {
                        if (fields[i] ~ /^SN:/) {
                            contig = substr(fields[i], 4)
                            keep[contig] = 1
                        }
                    }
                }
            }
            close(dict)
        }
        /^##contig=<ID=/ {
            contig = \$0
            sub(/^##contig=<ID=/, "", contig)
            sub(/[,>].*\$/, "", contig)
            if (keep[contig]) print
            next
        }
        /^#/ {
            print
            next
        }
        keep[\$1] {
            print
        }
    ' > sd_locs.prepared.vcf

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    gzip: \$(gzip --version 2>/dev/null | head -n 1 || echo "unknown")
    awk: \$(awk -W version 2>&1 | head -n 1 || echo "unknown")
END_VERSIONS
    """

    stub:
    """
    touch sd_locs.prepared.vcf

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    gzip: "stub"
END_VERSIONS
    """
}
