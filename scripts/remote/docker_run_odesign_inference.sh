#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/docker_run_odesign_inference.sh --input configs/gaba_odesign_motif_scaffold.json [--dry-run]

Environment:
  IMAGE_REF              Defaults to ghcr.io/oectprotein/oect-odesign:cuda12.1-open
  PROJECT_ROOT           Defaults to the repository root inferred from this script
  HOST_ODESIGN_DATA_DIR  Defaults to <project>/data/foundry-models/odesign/data
  HOST_ODESIGN_CKPT_DIR  Defaults to <project>/data/foundry-models/odesign/ckpt
  CONTAINER_PROJECT_ROOT Defaults to /workspace/oect-protein-design
EOF
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
project_root="${PROJECT_ROOT:-$(cd "${script_dir}/../.." && pwd)}"
image_ref="${IMAGE_REF:-ghcr.io/oectprotein/oect-odesign:cuda12.1-open}"
host_odesign_data_dir="${HOST_ODESIGN_DATA_DIR:-${project_root}/data/foundry-models/odesign/data}"
host_odesign_ckpt_dir="${HOST_ODESIGN_CKPT_DIR:-${project_root}/data/foundry-models/odesign/ckpt}"
container_project_root="${CONTAINER_PROJECT_ROOT:-/workspace/oect-protein-design}"

if [[ ! -d "${project_root}" ]]; then
    echo "ERROR: project root not found: ${project_root}"
    exit 1
fi

docker run --rm --gpus all --shm-size=8g \
    -v "${project_root}:${container_project_root}" \
    -v "${host_odesign_data_dir}:/models/odesign/data" \
    -v "${host_odesign_ckpt_dir}:/models/odesign/ckpt" \
    "${image_ref}" \
    bash "${container_project_root}/scripts/remote/run_odesign_inference.sh" "$@"
