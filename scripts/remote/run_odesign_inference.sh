#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/run_odesign_inference.sh --input configs/gaba_odesign_motif_scaffold.json [--dry-run]

Environment:
  PROJECT_ROOT        Defaults to the repository root inferred from this script
  PYTHON_BIN          Defaults to python
  ODESIGN_DATA_DIR    Defaults to /models/odesign/data
  ODESIGN_CKPT_DIR    Defaults to /models/odesign/ckpt
  OUTPUT_DIR          Defaults to <project>/outputs/stage_A_odesign
EOF
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

dry_run=false
for arg in "$@"; do
    if [[ "${arg}" == "--dry-run" ]]; then
        dry_run=true
        break
    fi
done

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
project_root="${PROJECT_ROOT:-$(cd "${script_dir}/../.." && pwd)}"
python_bin="${PYTHON_BIN:-python}"
odesign_data_dir="${ODESIGN_DATA_DIR:-/models/odesign/data}"
odesign_ckpt_dir="${ODESIGN_CKPT_DIR:-/models/odesign/ckpt}"
output_dir="${OUTPUT_DIR:-${project_root}/outputs/stage_A_odesign}"

if [[ ! -d "${project_root}" ]]; then
    echo "ERROR: project root not found: ${project_root}"
    exit 1
fi

if [[ "${dry_run}" != "true" && ! -d "${odesign_data_dir}" ]]; then
    echo "ERROR: ODesign data directory not found: ${odesign_data_dir}"
    exit 1
fi

if [[ "${dry_run}" != "true" && ! -d "${odesign_ckpt_dir}" ]]; then
    echo "ERROR: ODesign checkpoint directory not found: ${odesign_ckpt_dir}"
    exit 1
fi

cd "${project_root}"

exec "${python_bin}" scripts/02_odesign.py \
    --python-executable "${python_bin}" \
    --validator-python-executable "${python_bin}" \
    --data-root-dir "${odesign_data_dir}" \
    --ckpt-root-dir "${odesign_ckpt_dir}" \
    --output-dir "${output_dir}" \
    "$@"

