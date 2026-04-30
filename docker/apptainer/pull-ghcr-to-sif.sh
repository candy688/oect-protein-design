#!/usr/bin/env bash
set -euo pipefail

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERROR: apptainer is required to pull a SIF image."
    exit 1
fi

IMAGE_REF="${IMAGE_REF:-docker://ghcr.io/oectprotein/oect-odesign:cuda12.1-open}"
OUTPUT_SIF="${OUTPUT_SIF:-oect-odesign_cuda12.1-open.sif}"

apptainer pull "${OUTPUT_SIF}" "${IMAGE_REF}"

printf 'Pulled %s -> %s\n' "${IMAGE_REF}" "${OUTPUT_SIF}"

