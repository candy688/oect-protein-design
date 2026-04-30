#!/usr/bin/env bash
#SBATCH --job-name=odesign-gaba
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  sbatch scripts/remote/slurm_odesign_inference.sh --input configs/gaba_odesign_motif_scaffold.json [--dry-run]

Required environment:
  SIF_IMAGE              Path to the Apptainer image pulled from GHCR
  PROJECT_ROOT           Host path of the repository checkout
  HOST_ODESIGN_DATA_DIR  Host path containing components.v20240608.cif files
  HOST_ODESIGN_CKPT_DIR  Host path containing ODesign checkpoints
EOF
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

: "${SIF_IMAGE:?ERROR: SIF_IMAGE must be set}"
: "${PROJECT_ROOT:?ERROR: PROJECT_ROOT must be set}"
: "${HOST_ODESIGN_DATA_DIR:?ERROR: HOST_ODESIGN_DATA_DIR must be set}"
: "${HOST_ODESIGN_CKPT_DIR:?ERROR: HOST_ODESIGN_CKPT_DIR must be set}"

container_project_root="/workspace/oect-protein-design"

apptainer exec --nv \
    -B "${PROJECT_ROOT}:${container_project_root}" \
    -B "${HOST_ODESIGN_DATA_DIR}:/models/odesign/data" \
    -B "${HOST_ODESIGN_CKPT_DIR}:/models/odesign/ckpt" \
    "${SIF_IMAGE}" \
    bash "${container_project_root}/scripts/remote/run_odesign_inference.sh" "$@"
