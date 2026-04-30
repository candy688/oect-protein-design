#!/usr/bin/env bash
# ================================================================
# ODesign 完整运行脚本 — GABA 构象开关蛋白 de novo 设计
# 对应 Pipeline Phase 1 的生成式设计阶段
# 参考：https://github.com/OTeam-AI4S/ODesign
# ================================================================

set -e

PROJECT_DIR="$(pwd)"
ODESIGN_DIR="${PROJECT_DIR}/ODesign"
CKPT_DIR="${PROJECT_DIR}/ckpt"
DATA_DIR="${PROJECT_DIR}/data"
OUTPUT_DIR="${PROJECT_DIR}/outputs"

# ----------------------------------------------------------------
# Step 1 — 环境准备（首次运行）
# ----------------------------------------------------------------
setup_environment() {
  echo ">>> [1/5] 克隆 ODesign 仓库..."
  if [ ! -d "${ODESIGN_DIR}" ]; then
    git clone https://github.com/OTeam-AI4S/ODesign.git "${ODESIGN_DIR}"
  fi

  echo ">>> [2/5] 创建 conda 环境..."
  conda create -n odesign python=3.10 -y || true
  source activate odesign

  echo ">>> [3/5] 安装依赖（cuda 12.1）..."
  cd "${ODESIGN_DIR}"
  pip install -r requirements.txt -f https://data.pyg.org/whl/torch-2.3.1+cu121.html
  conda install -c conda-forge biotite=1.2.0 -y

  echo ">>> [4/5] 下载模型权重..."
  mkdir -p "${CKPT_DIR}"
  bash ./ckpt/get_odesign_ckpt.sh "${CKPT_DIR}"

  echo ">>> [5/5] 下载配体数据库..."
  mkdir -p "${DATA_DIR}"
  echo "请手动下载 components.v20240608.cif 和 components.v20240608.cif.rdkit_mol.pkl"
  echo "放置路径：${DATA_DIR}/"
}

# ----------------------------------------------------------------
# Step 2 — 下载 GABA 参考 PDB 结构
# ----------------------------------------------------------------
download_pdb_templates() {
  echo ">>> 下载 GABA-B VFT 参考 PDB..."
  mkdir -p "${DATA_DIR}/pdb"
  cd "${DATA_DIR}/pdb"
  for pdb_id in 4MS3 4MS4 4MQE 4MR7 4MR8 4MS1 4MQF 4MRM 4PAS; do
    if [ ! -f "${pdb_id}.cif" ]; then
      wget "https://files.rcsb.org/download/${pdb_id}.cif" -O "${pdb_id}.cif"
    fi
  done
  cd "${PROJECT_DIR}"
}

# ----------------------------------------------------------------
# Step 3 — 配体结合蛋白模式：以 GABA SMILES 为靶标
# ----------------------------------------------------------------
run_ligand_binding_mode() {
  echo ">>> 运行 ODesign 配体结合蛋白模式..."
  cd "${ODESIGN_DIR}"

  export CUDA_VISIBLE_DEVICES=0

  bash inference_demo.sh \
    infer_model_name=odesign_base_prot_flex \
    design_modality=protein \
    data_root_dir="${DATA_DIR}" \
    ckpt_root_dir="${CKPT_DIR}" \
    input_json_path="${PROJECT_DIR}/configs/odesign_GABA_ligand_binding.json" \
    exp_name="GABA_ligand_binder_$(date +%Y%m%d)" \
    seeds="[42, 123, 456, 789, 1011]" \
    N_sample=800 \
    use_msa=false \
    num_workers=4 \
    exp.invfold_topk=8
}

# ----------------------------------------------------------------
# Step 4 — Motif scaffolding 模式
# ----------------------------------------------------------------
run_motif_scaffold_mode() {
  echo ">>> 运行 ODesign motif scaffolding 模式..."
  cd "${ODESIGN_DIR}"

  bash inference_demo.sh \
    infer_model_name=odesign_base_prot_flex \
    design_modality=protein \
    data_root_dir="${DATA_DIR}" \
    ckpt_root_dir="${CKPT_DIR}" \
    input_json_path="${PROJECT_DIR}/configs/odesign_GABA_motif_scaffold.json" \
    exp_name="GABA_motif_scaffold_$(date +%Y%m%d)" \
    seeds="[100, 200, 300, 400, 500]" \
    N_sample=1000 \
    exp.invfold_topk=5
}

# ----------------------------------------------------------------
# Step 5 — 后处理
# ----------------------------------------------------------------
post_process() {
  echo ">>> 整合输出..."
  cd "${PROJECT_DIR}"
  mkdir -p "${OUTPUT_DIR}/raw_designs"

  find "${ODESIGN_DIR}/outputs" -name "*.cif" | \
    xargs -I {} cp {} "${OUTPUT_DIR}/raw_designs/"

  python3 scripts/codon_optimize_ecoli.py \
    -i "${OUTPUT_DIR}/top5_designs.fasta" \
    -o "${OUTPUT_DIR}/top5_mRNA.fasta"

  echo ">>> 完成。下一步：进入 Pipeline Phase 2（RoseTTAFold3 验证筛选）"
}

# ----------------------------------------------------------------
# 主入口
# ----------------------------------------------------------------
main() {
  echo "======================================================"
  echo "  ODesign — GABA 构象开关蛋白 de novo 设计 Pipeline"
  echo "======================================================"

  case "${1:-all}" in
    setup)  setup_environment ;;
    pdb)    download_pdb_templates ;;
    ligand) run_ligand_binding_mode ;;
    motif)  run_motif_scaffold_mode ;;
    post)   post_process ;;
    all)    setup_environment
            download_pdb_templates
            run_ligand_binding_mode
            run_motif_scaffold_mode
            post_process
            ;;
    *)      echo "用法：$0 {setup|pdb|ligand|motif|post|all}"
            exit 1 ;;
  esac
}

main "$@"
