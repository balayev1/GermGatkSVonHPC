#!/usr/bin/env nextflow

import groovy.json.JsonOutput

process GATKSV_STRIPYWORKFLOW {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam_or_cram_file), path(bam_or_cram_index), path(ped_file)

    output:
    tuple val(meta), path("${meta.id}/${meta.id}.json"), emit: stripy_json
    tuple val(meta), path("${meta.id}/${meta.id}.tsv"), emit: stripy_tsv
    tuple val(meta), path("${meta.id}/${meta.id}.html"), emit: stripy_html
    tuple val(meta), path("${meta.id}/${meta.id}.vcf"), emit: stripy_vcf, optional: true
    path "versions.yml", emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def template_path = file(params.stripyworkflow_template).toAbsolutePath()
    def static_json = JsonOutput.prettyPrint(JsonOutput.toJson(params.tool_inputs?.stripy_workflow ?: [:]))
    def dynamic = [
        "StripyWorkflow.bam_or_cram_file"  : bam_or_cram_file.toRealPath().toString(),
        "StripyWorkflow.bam_or_cram_index" : bam_or_cram_index.toRealPath().toString(),
        "StripyWorkflow.ped_file"          : ped_file.toRealPath().toString(),
        "StripyWorkflow.reference_fasta"   : file(params.reference_fasta, checkIfExists: true).toRealPath().toString(),
        "StripyWorkflow.reference_fasta_fai": file(params.reference_index, checkIfExists: true).toRealPath().toString(),
        "StripyWorkflow.sample_name"       : prefix.toString()
    ]
    def dynamic_json = JsonOutput.prettyPrint(JsonOutput.toJson(dynamic))
    def require_vcf = params.stripy_vcf ? 1 : 0

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATKSV STRIPYWORKFLOW] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    """
    cat > stripy_static.json <<'EOF_STATIC_JSON'
${static_json}
EOF_STATIC_JSON

    cat > stripy_dynamic.json <<'EOF_DYNAMIC_JSON'
${dynamic_json}
EOF_DYNAMIC_JSON

    render_json_template.py \
        --template ${template_path} \
        --out stripy_inputs.json \
        --merge-json-file stripy_static.json \
        --merge-json-file stripy_dynamic.json

    unset PYTHONHOME PYTHONPATH CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL

    java -Xmx${avail_mem}M \
        -Dconfig.file=${params.cromwell_config} -jar ${params.cromwell_jar} \
        run ${params.stripyworkflow_wdl} \
        -i stripy_inputs.json \
        -p ${params.deps_zip}

    mkdir -p "${prefix}"

    copy_outputs() {
        local pattern="\$1"
        local required="\${2:-1}"
        local found=0
        while IFS= read -r -d '' source; do
            found=1
            cp -L "\$source" "${prefix}/\$(basename "\$source")"
        done < <(find cromwell-executions/StripyWorkflow -type f -name "\${pattern}" -print0)

        if [[ "\$required" -eq 1 && "\$found" -eq 0 ]]; then
            echo "ERROR: Expected StripyWorkflow output(s) not found for pattern: \${pattern}" >&2
            exit 1
        fi
    }

    copy_outputs "${prefix}.json" 1
    copy_outputs "${prefix}.tsv" 1
    copy_outputs "${prefix}.html" 1
    copy_outputs "${prefix}.vcf" ${require_vcf}

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    java: \$(java -version 2>&1 | head -n 1 | sed 's/^.*version[[:space:]]*"//; s/".*\$//')
END_VERSIONS
    """

    stub:
    def sample_id = task.ext.prefix ?: "${meta.id}"
    def vcf_cmd = params.stripy_vcf ? "touch ${sample_id}/${sample_id}.vcf" : ""
    """
    mkdir -p ${sample_id}
    touch ${sample_id}/${sample_id}.json
    touch ${sample_id}/${sample_id}.tsv
    touch ${sample_id}/${sample_id}.html
    ${vcf_cmd}

    cat <<-END_VERSIONS > versions.yml
"${task.process}":
    java: "stub"
END_VERSIONS
    """
}
