#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash scripts/remote/pull_assets.sh --checkpoint-dir /path/to/ckpt --data-dir /path/to/data [--model odesign_base_prot_flex]

Environment:
  ODESIGN_COMPONENTS_CIF_URL   Optional direct URL for components.v20240608.cif
  ODESIGN_COMPONENTS_PKL_URL   Optional direct URL for components.v20240608.cif.rdkit_mol.pkl

This script downloads the public ODesign checkpoint and can also fetch the required
inference data if direct URLs are supplied through the environment. Otherwise it exits
after downloading the checkpoint and prints the official upstream data source.
EOF
}

checkpoint_dir=""
data_dir=""
model_name="odesign_base_prot_flex"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --checkpoint-dir)
            checkpoint_dir="$2"
            shift 2
            ;;
        --data-dir)
            data_dir="$2"
            shift 2
            ;;
        --model)
            model_name="$2"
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

if [[ -z "${checkpoint_dir}" || -z "${data_dir}" ]]; then
    echo "ERROR: --checkpoint-dir and --data-dir are required."
    usage
    exit 1
fi

mkdir -p "${checkpoint_dir}" "${data_dir}"

download_file() {
    local url="$1"
    local output_path="$2"
    curl -L -C - --fail --retry 5 --retry-delay 5 --output "${output_path}" "${url}"
}

expected_min_checkpoint_size() {
    case "${model_name}" in
        odesign_base_prot_flex)
            echo 4000000000
            ;;
        *)
            echo 0
            ;;
    esac
}

checkpoint_path="${checkpoint_dir}/${model_name}.pt"
checkpoint_url="https://huggingface.co/The-Institute-for-AI-Molecular-Design/ODesign/resolve/main/ckpt/${model_name}.pt?download=true"

download_file "${checkpoint_url}" "${checkpoint_path}"

checkpoint_size=$(stat -c %s "${checkpoint_path}" 2>/dev/null || stat -f %z "${checkpoint_path}")
min_checkpoint_size=$(expected_min_checkpoint_size)
if [[ "${min_checkpoint_size}" -gt 0 && "${checkpoint_size}" -lt "${min_checkpoint_size}" ]]; then
    rm -f "${checkpoint_path}"
    echo "ERROR: checkpoint download looks truncated (${checkpoint_size} bytes, expected at least ${min_checkpoint_size})."
    exit 1
fi

printf 'Checkpoint ready: %s (%s bytes)\n' "${checkpoint_path}" "${checkpoint_size}"

if [[ -n "${ODESIGN_COMPONENTS_CIF_URL:-}" && -n "${ODESIGN_COMPONENTS_PKL_URL:-}" ]]; then
    download_file "${ODESIGN_COMPONENTS_CIF_URL}" "${data_dir}/components.v20240608.cif"
    download_file "${ODESIGN_COMPONENTS_PKL_URL}" "${data_dir}/components.v20240608.cif.rdkit_mol.pkl"
    echo "Inference data downloaded into ${data_dir}"
    exit 0
fi

cat <<EOF
Checkpoint download completed.

The remaining ODesign inference data must be placed into:
  ${data_dir}/components.v20240608.cif
  ${data_dir}/components.v20240608.cif.rdkit_mol.pkl

Upstream distributes these files from:
  https://drive.google.com/drive/folders/1wPmwIrC3G52q1JFY0RXY95tjKDl7YEln?usp=drive_link

To let this script fetch them automatically, export:
  ODESIGN_COMPONENTS_CIF_URL=<direct-file-url>
  ODESIGN_COMPONENTS_PKL_URL=<direct-file-url>
and run the script again.
EOF

