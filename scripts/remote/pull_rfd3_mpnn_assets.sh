#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/pull_rfd3_mpnn_assets.sh --checkpoint-dir /path/to/checkpoints

This script installs the RFdiffusion3 checkpoint through the `foundry` CLI and
downloads the legacy ProteinMPNN and LigandMPNN weights used by the current
project scripts.
EOF
}

checkpoint_dir=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --checkpoint-dir)
            checkpoint_dir="$2"
            shift 2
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

if [[ -z "${checkpoint_dir}" ]]; then
    echo "ERROR: --checkpoint-dir is required."
    usage
    exit 1
fi

mkdir -p "${checkpoint_dir}"
export FOUNDRY_CHECKPOINT_DIRS="${checkpoint_dir}"

foundry install rfd3 --checkpoint-dir "${checkpoint_dir}"

download_weight() {
    local url="$1"
    local output_path="$2"
    curl -L -C - --fail --retry 5 --retry-delay 5 --output "${output_path}" "${url}"
}

download_weight \
    "https://files.ipd.uw.edu/pub/ligandmpnn/proteinmpnn_v_48_020.pt" \
    "${checkpoint_dir}/proteinmpnn_v_48_020.pt"
download_weight \
    "https://files.ipd.uw.edu/pub/ligandmpnn/ligandmpnn_v_32_010_25.pt" \
    "${checkpoint_dir}/ligandmpnn_v_32_010_25.pt"

printf 'RFdiffusion3 and MPNN assets ready under %s\n' "${checkpoint_dir}"

