#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/run_rfd3_mpnn_pipeline.sh --rfd3-input configs/gaba_binder_rfd3.json --work-dir outputs/rfd3_public

Environment:
  PROJECT_ROOT           Defaults to the repository root inferred from this script
  PYTHON_BIN             Defaults to python
  FOUNDRY_CHECKPOINT_DIRS Must point to the directory containing RFdiffusion3 and MPNN weights
EOF
}

if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
project_root="${PROJECT_ROOT:-$(cd "${script_dir}/../.." && pwd)}"
python_bin="${PYTHON_BIN:-python}"
rfd3_input=""
work_dir=""
model_type="ligand_mpnn"
n_batches="8"
seed="42"
dry_run=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --rfd3-input)
            rfd3_input="$2"
            shift 2
            ;;
        --work-dir)
            work_dir="$2"
            shift 2
            ;;
        --model-type)
            model_type="$2"
            shift 2
            ;;
        --n-batches)
            n_batches="$2"
            shift 2
            ;;
        --seed)
            seed="$2"
            shift 2
            ;;
        --dry-run)
            dry_run=true
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: unknown argument: $1"
            usage
            exit 1
            ;;
    esac
done

if [[ -z "${rfd3_input}" || -z "${work_dir}" ]]; then
    echo "ERROR: --rfd3-input and --work-dir are required."
    usage
    exit 1
fi

if [[ -z "${FOUNDRY_CHECKPOINT_DIRS:-}" && "${dry_run}" != "true" ]]; then
    echo "ERROR: FOUNDRY_CHECKPOINT_DIRS must point to the checkpoint directory."
    exit 1
fi

cd "${project_root}"

backbone_dir="${work_dir}/backbones"
sequence_dir="${work_dir}/sequences"

rfd3_cmd=(
    "${python_bin}" "scripts/02_run_rfd3.py"
    "--input" "${rfd3_input}"
    "--out-dir" "${backbone_dir}"
)
mpnn_cmd=(
    "${python_bin}" "scripts/03_run_ligandmpnn.py"
    "--backbone-dir" "${backbone_dir}"
    "--output-dir" "${sequence_dir}"
    "--model-type" "${model_type}"
    "--n-batches" "${n_batches}"
    "--seed" "${seed}"
)

if [[ "${dry_run}" == "true" ]]; then
    printf 'DRY RUN\n%s\n%s\n' "${rfd3_cmd[*]}" "${mpnn_cmd[*]}"
    exit 0
fi

"${rfd3_cmd[@]}"
"${mpnn_cmd[@]}"

