# GermGatkSVonHPC

HPC-tailored germline structural variant and copy number variant calling with
[GATK-SV](https://broadinstitute.github.io/gatk-sv/), Nextflow, and Cromwell.

Nextflow orchestrates the cohort workflow and submits tasks to Slurm. The GATK-SV
wrappers run WDL workflows with Cromwell, whose Slurm backend executes the WDL
tasks in containers. This repository contains the orchestration and cluster
configuration, not the GATK-SV WDL bundle, reference data, or cohort inputs.

## Workflow overview

![GermGatkSVonHPC workflow overview from sample processing through VCF refinement](docs/gatk-sv-pipeline-overview.svg)

The diagram includes the standalone post-integration `MainVcfQc` branch used in
the development workflow. In this checkout, VCF QC runs inside
`FilterGenotypes` when `filter_genotypes_run_qc` is enabled.

| Phase | Scope |
| --- | --- |
| Sample processing | Validate the sample sheet and PED, collect insert-size and SV evidence, and run sample QC. STRipy and automatic batching are configurable. |
| Batched analysis | Train gCNV, aggregate evidence, cluster SVs, filter sites and samples, and call genomic disorder CNVs. |
| Joint cohort calling | Merge sites, genotype retained samples, refine CNV genotypes, combine batches, and resolve complex SVs. |
| VCF refinement | Compare with raw calls, score and filter genotypes, integrate genomic disorder CNVs, annotate the VCF, and optionally make read-depth plots. |

## Requirements

- Slurm and shared storage readable from the submit host, compute nodes, and containers.
- Nextflow **25.10.2 or newer** and Java **17**. The example launcher uses
  Cromwell **91**; obtain the JAR from the [Cromwell releases](https://github.com/broadinstitute/cromwell/releases).
- Singularity, or Apptainer configured for both Nextflow and the Cromwell
  backend. The `apptainer` profile changes Nextflow's runtime; the bundled
  Cromwell submit commands still invoke `singularity`.
- A compatible [GATK-SV WDL bundle](https://github.com/broadinstitute/gatk-sv),
  its Cromwell import archive (`deps.zip`), and the corresponding container
  images. Keep the WDLs and image versions matched. The configured bundle
  references a local patched checkout; cloning upstream alone does not
  reproduce that bundle.
- GRCh38 reference files and the auxiliary resources required by the enabled
  steps, including the genomic disorder reference data and any QC benchmark
  datasets you configure.

## Prepare inputs

Supply one row per sample and use paths visible to the cluster. The
[validator](bin/check_samplesheet.py) accepts CSV or TSV and requires these six
columns. In this example, the two samples share a batch and cohort:

```csv
sample_id,bam_or_cram,bai_or_crai,sample_set_id,sample_set_set_id,cohort_ped
sample01,/shared/inputs/sample01.cram,/shared/inputs/sample01.cram.crai,batch01,cohort01,/shared/inputs/cohort01.ped
sample02,/shared/inputs/sample02.bam,/shared/inputs/sample02.bam.bai,batch01,cohort01,/shared/inputs/cohort01.ped
```

- Match sample IDs across alignment read groups, the sample sheet, and the PED.
  The PED contains family ID, sample ID, paternal ID, maternal ID, sex, and
  phenotype.
- `sample_set_id` identifies the input batch; `sample_set_set_id` identifies
  the cohort for joint calling. With `run_batching = false`, the supplied
  batch assignments are used.
- Use the same reference build and contig names across the alignments, FASTA,
  and annotation resources. Supply sample population assignments through
  `annotate_vcf_sample_pop_assignments` when using population-specific annotation.

## Configure your cluster

The checked-in paths, account, partitions, and mount points are specific to
the original cluster. Replace them before running elsewhere.

| File | What to configure |
| --- | --- |
| [nextflow.config](nextflow.config) | Input and output paths, Slurm account and partitions, shared scratch and container cache, `gatk_sv_dir`, `deps_zip`, `cromwell_jar`, and enabled steps. |
| [conf/igenomes.config](conf/igenomes.config) | FASTA, sequence dictionary, contig and interval files, masks, annotation tracks, and benchmark datasets. |
| [conf/wdl.config](conf/wdl.config) and [conf/dockers.config](conf/dockers.config) | WDL entry points and compatible container images. |
| [conf/base.config](conf/base.config) and [conf/cromwell.config](conf/cromwell.config) | Nextflow resources and Cromwell child-job submission, including partitions and bind mounts. Review the per-workflow Cromwell configs in [conf/](conf/) as well. |
| [conf/tool_inputs/](conf/tool_inputs/) | Mode-specific WDL inputs and optional thresholds. The wrappers supply sample- and batch-specific paths at runtime. |

Point `gatk_sv_dir` at the prepared bundle and `deps_zip` at its import
archive, keeping the WDL import paths intact. Make the references, inputs,
work directory, and image cache available to both orchestration layers.

## Run

Clone the repository, apply the site configuration above, and launch from a
Slurm allocation that permits job submission:

```bash
git clone https://github.com/balayev1/GermGatkSVonHPC.git
cd GermGatkSVonHPC

nextflow run main.nf -profile singularity \
  --input /shared/inputs/samples.csv \
  --outdir /shared/results/germgatksv \
  -work-dir /shared/scratch/germgatksv/work
```

For batch submission, first adapt the account, partitions, module loads,
and cache settings in [slurm/nextflow.slurm](slurm/nextflow.slurm), then run
`sbatch slurm/nextflow.slurm` from the repository root. The supplied launcher
defaults to `-resume`; omit that flag for a fresh run.

To resume, keep the launch directory's `.nextflow` cache and the same
Nextflow work directory. Rerun with `-resume`, or use
`-resume <run_name_or_session_id>` after identifying the run with
`nextflow log`. Nextflow reuses matching completed tasks; it does not
resume by jumping to an arbitrary named stage.

## Results and troubleshooting

Results are published into stage-specific directories under `--outdir`.

| Directory | Key outputs |
| --- | --- |
| `SAMPLEQC/`, `CLUSTERBATCH/`, `FILTERBATCHSAMPLES/` | Sample QC reports and plots, clustered callsets, and outlier-filtered batch inputs. |
| `FILTERGENOTYPES/` | Genotype-filtered callsets and QC outputs when enabled. |
| `CALLGENOMICDISORDERCNVS/`, `INTEGRATEGDVCF/` | Genomic disorder calls and the integrated cohort VCF with its index. |
| `ANNOTATEVCF/` | Annotated cohort VCF and index when annotation is enabled. |
| `VISUALIZECNVS/` | Read-depth plot archive when visualization is enabled. |

Check the retained sample list and QC reports before using the final
callset. If the run fails, start with the Slurm launcher logs and
`.nextflow.log`, then inspect the failed task's `.command.err` and any
nested Cromwell call logs. Keep the work directory until the run and
outputs have been verified.

The workflow diagram is adapted from the Broad Institute's
[GATK-SV module overview](https://broadinstitute.github.io/gatk-sv/docs/modules/).
