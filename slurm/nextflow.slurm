#!/bin/bash
#SBATCH --job-name=GATK_SV_Master
#SBATCH --output=logs/nf_gatksv_%j.out
#SBATCH --error=logs/nf_gatksv_%j.err
#SBATCH -A venteicher_30050
#SBATCH --partition=asvnode1,msibigmem
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=96:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=balay011@umn.edu

# Override these environment variables when moving to another HPC cluster.
PIPELINE_GROUP="${PIPELINE_GROUP:-venteicher_30050}"
PIPELINE_PROFILES="${PIPELINE_PROFILES:-singularity}"
NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-/scratch.global/balay011/singularity_cache}"
NXF_ENTRYPOINT="${NXF_ENTRYPOINT:-main.nf}"
NXF_ARGS="${NXF_ARGS:--resume}"

# Make logs directory
mkdir -p logs

# Load required modules
module load nextflow
module load java/openjdk-17.0.2
module load singularity

# Singularity cachedir
export NXF_SINGULARITY_CACHEDIR
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

# Run the pipeline
NXF_CMD="nextflow run ${NXF_ENTRYPOINT} -profile ${PIPELINE_PROFILES} ${NXF_ARGS}"
if [[ -n "$PIPELINE_GROUP" ]]; then
    sg "$PIPELINE_GROUP" -c "$NXF_CMD"
else
    eval "$NXF_CMD"
fi
