FROM nvidia/cuda:12.1.1-cudnn8-devel-ubuntu22.04

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    DEBIAN_FRONTEND=noninteractive \
    PROJECT_ROOT=/workspace/oect-protein-design \
    ODESIGN_DATA_DIR=/models/odesign/data \
    ODESIGN_CKPT_DIR=/models/odesign/ckpt \
    CUTLASS_PATH=/kernels/cutlass \
    LAYERNORM_TYPE=fast_layernorm \
    PATH=/usr/local/bin:$PATH

RUN apt-get update && apt-get install -y --allow-downgrades --allow-change-held-packages --no-install-recommends \
    build-essential \
    ca-certificates \
    cmake \
    curl \
    fontconfig \
    g++-12 \
    git \
    libglib2.0-0 \
    libgl1-mesa-glx \
    libibverbs1 \
    libjpeg-dev \
    libpng-dev \
    librdmacm1 \
    ibverbs-providers \
    tzdata \
    wget \
    && rm -rf /var/lib/apt/lists/*

ARG PYTHON_VERSION=3.10
RUN wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /tmp/install-conda.sh \
    && chmod +x /tmp/install-conda.sh \
    && bash /tmp/install-conda.sh -b -f -p /usr/local \
    && rm -f /tmp/install-conda.sh

RUN conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/main \
    && conda tos accept --override-channels --channel https://repo.anaconda.com/pkgs/r \
    && conda install -y python=${PYTHON_VERSION} \
    && conda clean -afy

WORKDIR ${PROJECT_ROOT}
COPY . ${PROJECT_ROOT}

RUN pip install --no-cache-dir \
        -r ${PROJECT_ROOT}/data/foundry-models/odesign/requirements.txt \
        -f https://data.pyg.org/whl/torch-2.3.1+cu121.html \
    && pip install --no-cache-dir biotite==1.2.0 \
    && git clone -b v3.5.1 https://github.com/NVIDIA/cutlass.git /kernels/cutlass \
    && mkdir -p ${ODESIGN_DATA_DIR} ${ODESIGN_CKPT_DIR} ${PROJECT_ROOT}/outputs ${PROJECT_ROOT}/logs \
    && chmod +x \
        ${PROJECT_ROOT}/docker/apptainer/pull-ghcr-to-sif.sh \
        ${PROJECT_ROOT}/scripts/remote/pull_assets.sh \
        ${PROJECT_ROOT}/scripts/remote/run_odesign_inference.sh \
        ${PROJECT_ROOT}/scripts/remote/slurm_odesign_inference.sh \
    && conda clean -afy

CMD ["/bin/bash"]

