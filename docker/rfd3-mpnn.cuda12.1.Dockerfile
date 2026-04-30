FROM nvidia/cuda:12.1.1-cudnn8-devel-ubuntu22.04

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    DEBIAN_FRONTEND=noninteractive \
    PROJECT_ROOT=/workspace/oect-protein-design \
    FOUNDRY_CHECKPOINT_DIRS=/models/foundry/checkpoints \
    PATH=/usr/local/bin:$PATH

RUN apt-get update && apt-get install -y --allow-downgrades --allow-change-held-packages --no-install-recommends \
    build-essential \
    ca-certificates \
    cmake \
    curl \
    git \
    libglib2.0-0 \
    libgl1-mesa-glx \
    libjpeg-dev \
    libpng-dev \
    tzdata \
    wget \
    && rm -rf /var/lib/apt/lists/*

ARG PYTHON_VERSION=3.12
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

RUN pip install --no-cache-dir "rc-foundry[rfd3]" \
    && mkdir -p ${FOUNDRY_CHECKPOINT_DIRS} ${PROJECT_ROOT}/outputs ${PROJECT_ROOT}/logs \
    && chmod +x \
        ${PROJECT_ROOT}/scripts/remote/pull_rfd3_mpnn_assets.sh \
        ${PROJECT_ROOT}/scripts/remote/run_rfd3_mpnn_pipeline.sh \
        ${PROJECT_ROOT}/scripts/remote/docker_run_rfd3_mpnn.sh \
    && conda clean -afy

CMD ["/bin/bash"]

