#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/docker_run_rfd3_mpnn.sh --rfd3-input configs/gaba_binder_rfd3.json --work-dir outputs/rfd3_public

Environment:
  IMAGE_REF              Defaults to ghcr.io/oectprotein/oect-rfd3-mpnn:cuda12.1-open
  PROJECT_ROOT           Defaults to the repository root inferred from this script
  HOST_CHECKPOINT_DIR    Defaults to <project>/checkpoints
  CONTAINER_PROJECT_ROOT Defaults to /workspace/oect-protein-design
EOF
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
project_root="${PROJECT_ROOT:-$(cd "${script_dir}/../.." && pwd)}"
image_ref="${IMAGE_REF:-ghcr.io/oectprotein/oect-rfd3-mpnn:cuda12.1-open}"
host_checkpoint_dir="${HOST_CHECKPOINT_DIR:-${project_root}/checkpoints}"
container_project_root="${CONTAINER_PROJECT_ROOT:-/workspace/oect-protein-design}"

mkdir -p "${host_checkpoint_dir}"

docker run --rm --gpus all --shm-size=8g \
    -e FOUNDRY_CHECKPOINT_DIRS=/models/foundry/checkpoints \
    -v "${project_root}:${container_project_root}" \
    -v "${host_checkpoint_dir}:/models/foundry/checkpoints" \
    "${image_ref}" \
    bash "${container_project_root}/scripts/remote/run_rfd3_mpnn_pipeline.sh" "$@"

