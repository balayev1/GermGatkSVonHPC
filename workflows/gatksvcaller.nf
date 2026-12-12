/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE INPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
if (!params.input) {
    exit 1, 'Input samplesheet not specified!'
}
if (!params.sd_locs_vcf) {
    exit 1, "Genome resource 'sd_locs_vcf' is not configured for genome '${params.genome}'."
}
if (!params.reference_dict) {
    exit 1, "Genome resource 'reference_dict' is not configured for genome '${params.genome}'."
}

if (params.genome != 'GRCh38') {
    error 'Genomic disorder CNV calling requires the configured GRCh38 resource bundle.'
}
if (!(params.run_gather_batch_evidence && params.run_cluster_batch &&
      params.run_generate_batch_metrics && params.run_filter_genotypes)) {
    error 'The required genomic disorder workflows need GatherBatchEvidence, ClusterBatch, GenerateBatchMetrics, and FilterGenotypes.'
}
if (params.run_visualize_cnvs) {
    if (!(params.run_annotate_vcf && params.run_genotype_batch && params.run_merge_batch_sites)) {
        error 'VisualizeCnvs requires AnnotateVcf and the batch genotyping coverage inputs.'
    }
    file(params.visualizecnvs_wdl, checkIfExists: true)
}
[params.gd_call_wdl, params.gd_integrate_wdl, params.deps_zip].each { resource ->
    file(resource, checkIfExists: true)
}
def callInputs = params.tool_inputs.call_genomic_disorder_cnvs
[
    'reference_dict', 'reference_fasta', 'reference_fasta_fai', 'gd_table',
    'segdup_bed', 'centromere_bed', 'acrocentric_arm_bed', 'custom_mask_bed',
    'hard_inclusion_bed', 'par_bed', 'gaps_bed', 'gtf'
].each { key ->
    def resource = callInputs["CallGenomicDisorderCNVs.${key}"]
    if (!resource) {
        error "Missing genomic disorder CNV resource: ${key}"
    }
    file(resource, checkIfExists: true)
}
file(params.tool_inputs.integrate_gd_vcf['IntegrateGDVcf.contig_list'], checkIfExists: true)

ch_input = file(params.input)
ch_sd_locs_vcf = Channel.value(file(params.sd_locs_vcf, checkIfExists: true))
ch_reference_dict = Channel.value(file(params.reference_dict, checkIfExists: true))
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL/NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { INPUT_CHECK              } from '../subworkflows/local/input_check'
include { SAMPLE_PROCESSING        } from '../subworkflows/local/sample_processing'
include { BATCH_PROCESSING         } from '../subworkflows/local/batch_processing'
include { JOINT_COHORT_CALLING     } from '../subworkflows/local/joint_cohort_calling'
include { VCF_REFINEMENT         } from '../subworkflows/local/vcf_refinement'
include { GATKSV_CALLGENOMICDISORDERCNVS } from '../modules/local/call_genomic_disorder_cnvs'
include { GATKSV_VISUALIZECNVS } from '../modules/local/visualize_cnvs'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow GATKSVCALLER {
    main:
    ch_versions = Channel.empty()

    //
    // SUBWORKFLOW: Read in samplesheet, validate and stage input files
    //
    INPUT_CHECK (
        ch_input
    )
    ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)
    ch_sample = INPUT_CHECK.out.reads

    //
    // SUBWORKFLOW: Collect per-sample SV evidence, perform sample QC and create batches if necessary
    //
    SAMPLE_PROCESSING (
        ch_sample,
        ch_sd_locs_vcf,
        ch_reference_dict
    )
    ch_versions = ch_versions.mix(SAMPLE_PROCESSING.out.versions)

    //
    // SUBWORKFLOW: Train gCNV models per inferred cohort/batch grouping
    //
    BATCH_PROCESSING (
        SAMPLE_PROCESSING.out.train_gcnv_input,
        SAMPLE_PROCESSING.out.batch_evidence_input,
        SAMPLE_PROCESSING.out.outlier_sample_ids_by_batch,
        SAMPLE_PROCESSING.out.sd_locs_vcf,
        SAMPLE_PROCESSING.out.stripy_vcfs_by_batch
    )
    ch_versions = ch_versions.mix(BATCH_PROCESSING.out.versions)

    gdCallInput = BATCH_PROCESSING.out.merged_BAF
        .join(BATCH_PROCESSING.out.merged_BAF_index, failOnMismatch: true, failOnDuplicate: true)
        .join(BATCH_PROCESSING.out.merged_bincov, failOnMismatch: true, failOnDuplicate: true)
        .join(BATCH_PROCESSING.out.merged_bincov_index, failOnMismatch: true, failOnDuplicate: true)
        .join(BATCH_PROCESSING.out.generate_batch_metrics_ploidy_table, failOnMismatch: true, failOnDuplicate: true)
    GATKSV_CALLGENOMICDISORDERCNVS(gdCallInput)
    ch_versions = ch_versions.mix(GATKSV_CALLGENOMICDISORDERCNVS.out.versions)

    JOINT_COHORT_CALLING (
        BATCH_PROCESSING.out.batch_cohort,
        BATCH_PROCESSING.out.filtered_depth_vcf,
        BATCH_PROCESSING.out.filtered_pesr_vcf,
        BATCH_PROCESSING.out.filtered_batch_samples_file,
        BATCH_PROCESSING.out.generate_batch_metrics_ploidy_table,
        BATCH_PROCESSING.out.filter_batch_sites_cutoffs,
        BATCH_PROCESSING.out.merged_PE,
        BATCH_PROCESSING.out.merged_bincov,
        BATCH_PROCESSING.out.merged_bincov_index,
        BATCH_PROCESSING.out.merged_SR,
        BATCH_PROCESSING.out.median_cov,
        SAMPLE_PROCESSING.out.updated_ped
    )
    ch_versions = ch_versions.mix(JOINT_COHORT_CALLING.out.versions)

    VCF_REFINEMENT (
        BATCH_PROCESSING.out.batch_cohort,
        JOINT_COHORT_CALLING.out.cleaned_vcf,
        BATCH_PROCESSING.out.merged_PE,
        BATCH_PROCESSING.out.merged_PE_index,
        BATCH_PROCESSING.out.merged_dels,
        BATCH_PROCESSING.out.merged_dups,
        BATCH_PROCESSING.out.filtered_batch_samples_file,
        BATCH_PROCESSING.out.clustered_depth_vcf,
        BATCH_PROCESSING.out.clustered_depth_vcf_index,
        BATCH_PROCESSING.out.clustered_manta_vcf,
        BATCH_PROCESSING.out.clustered_manta_vcf_index,
        BATCH_PROCESSING.out.clustered_wham_vcf,
        BATCH_PROCESSING.out.clustered_wham_vcf_index,
        BATCH_PROCESSING.out.clustered_scramble_vcf,
        BATCH_PROCESSING.out.clustered_scramble_vcf_index,
        BATCH_PROCESSING.out.merged_stripy_vcf,
        SAMPLE_PROCESSING.out.updated_ped,
        GATKSV_CALLGENOMICDISORDERCNVS.out.gd_output_tarball,
        BATCH_PROCESSING.out.generate_batch_metrics_ploidy_table
    )
    ch_versions = ch_versions.mix(VCF_REFINEMENT.out.versions)

    if (params.run_visualize_cnvs) {
        visualizeCoverage = BATCH_PROCESSING.out.batch_cohort
            .join(JOINT_COHORT_CALLING.out.genotype_merged_bincov, failOnMismatch: true, failOnDuplicate: true)
            .join(JOINT_COHORT_CALLING.out.genotype_merged_bincov_index, failOnMismatch: true, failOnDuplicate: true)
            .join(JOINT_COHORT_CALLING.out.genotype_median_cov, failOnMismatch: true, failOnDuplicate: true)
            .map { batch, cohort, rd, index, median -> tuple(cohort, tuple(batch, rd, index, median)) }
            .groupTuple()
            .map { cohort, batches ->
                def ordered = batches.sort { it[0] }
                tuple(cohort, ordered.collect { it[1] }, ordered.collect { it[2] }, ordered.collect { it[3] })
            }
        visualizeInput = VCF_REFINEMENT.out.annotated_vcf
            .join(SAMPLE_PROCESSING.out.updated_ped, failOnMismatch: true, failOnDuplicate: true)
            .join(visualizeCoverage, failOnMismatch: true, failOnDuplicate: true)
            .map { cohort, vcf, ped, rd, indexes, medians -> tuple(cohort, vcf, rd, indexes, medians, ped) }
        GATKSV_VISUALIZECNVS(visualizeInput)
        ch_versions = ch_versions.mix(GATKSV_VISUALIZECNVS.out.versions)
    }
}
