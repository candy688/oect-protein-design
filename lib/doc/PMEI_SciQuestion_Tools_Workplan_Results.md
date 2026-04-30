# OECT × De Novo Protein: 科学问题、可用工具、工作计划与预期结果

## 截止 2026 年 4 月 15 日 · 结合医学/柔性电子背景

---

## 一、科学问题（一句话）

> **自然进化从未优化蛋白质与电子器件的信号界面。能否通过计算从头设计一类全新功能的人工蛋白——同时具备分子识别与电信号转导功能——使其直接作为有机电化学晶体管（OECT）的可编程分子-电学界面（Programmable Molecular-Electronic Interface, PMEI），实现对任意疾病标志物的按需超灵敏检测？**

### 1.1 医学背景：为什么需要这个？

| 临床痛点 | 现状 | PMEI 的解决方案 |
|----------|------|----------------|
| **GABA（抑制性神经递质）** 在癫痫/焦虑/抑郁中失调，但无法在床旁实时监测 | 金标准是 HPLC-MS（需样品前处理、大型仪器、小时级延迟）；GABA 无电活性、无荧光、MW仅103——传感界公认"最难检测的神经递质" | De novo 设计 GABA 构象开关蛋白，口袋精确互补 GABA 两性离子结构，触发 ECR → OECT 直读，60秒出结果 |
| **Aβ42 寡聚体** 是阿尔茨海默病最早的毒性标志物（比斑块早 10–20 年），但现有检测要么侵入性（腰穿CSF）要么不够灵敏 | 2025 年 FDA 批准首个血液 AD 检测（Fujirebio Lumipulse pTau217/Aβ42），但仍需大型免疫分析仪（Lumipulse G600II），无法 POC | De novo 设计 Aβ42 trap 蛋白 → 同一 OECT 平台 → 手持式 POC，0.1 pM 检测限，从 CSF 或指尖血 |

### 1.2 柔性电子背景：为什么选 OECT？

| OECT 核心优势 | 数值/事实 | 参考文献 |
|--------------|----------|---------|
| **跨导放大** | g_m > 10 mS，比 FET 高 1–2 个数量级 | *Nat. Rev. Electr. Eng.* 2024 |
| **水相操作** | 天然兼容生理溶液（PBS、CSF、血浆）| *npj Flex. Electron.* 2025 |
| **柔性/可穿戴** | 可制备于 PET/Parylene/Hydrogel 基底 | *Adv. Mater.* 2026 |
| **低功耗** | < 1 mW，适合 POC 和植入 | *Nat. Commun.* 2025 |
| **多模态集成** | 单芯片实现传感 + 信号处理 + 神经形态计算 | *Nat. Sensors* 2026 |

### 1.3 为什么现有方案解决不了？

```
Baker Lab        ─→ De novo 蛋白结合功能 ✅ → 电学信号输出 ❌（只用 CID/荧光/CryoEM）
OECT 社区        ─→ 器件性能极致 ✅     → 可编程识别层 ❌（只用天然抗体/酶/适配体）
E-AB 传感器      ─→ 构象变化信号 ✅     → 计算可编程 ❌（适配体靠 SELEX 筛选,非计算设计）

       │  GAP  │
       ▼       ▼
╔══════════════════════════════════════════════════════╗
║  PMEI: De novo 设计蛋白 × OECT = 可编程分子-电学界面  ║
║  首次实现 "计算设计 → 电信号功能" 的蛋白质新功能类别   ║
╚══════════════════════════════════════════════════════╝
```

---

## 二、2026 年 4 月可用的最新工具/模型

### 2.1 蛋白质设计工具链

| 工具 | 版本/发布时间 | 功能 | 本项目使用方式 | 当前 Pipeline 状态 |
|------|-------------|------|--------------|-------------------|
| **RFdiffusion3 (RFd3)** | 2025.12 开源 | 全原子扩散模型，配体条件化骨架生成，实验命中率 5–23% | `02_run_rfd3.py`：GABA 口袋 motif scaffolding + Aβ42 binder 设计 | ✅ 已集成 |
| **LigandMPNN** | 2024+ | 配体感知序列设计，考虑小分子口袋环境优化序列 | `03_run_ligandmpnn.py`：为 RFd3 骨架生成最优氨基酸序列 | ✅ 已集成 |
| **RosettaFold3 (RF3)** | Foundry 0.1.7 | 结构预测+验证，pLDDT/pTM/PAE 评分 | `04_run_af2_screen.py`：筛选设计质量（pLDDT≥85, pTM≥0.7, PAE≤5） | ✅ 已集成 |
| **Boltz-2** | 2025.06, MIT 开源 | **结构+结合亲和力联合预测**，比 FEP 快 1000 倍 | `05_run_boltz2.py`：预测 apo/holo 两态结构 + GABA 结合 ΔG | ⚠️ 已预留脚本名，待实现 |
| **AlphaFold3** | 2024 (Server) | 蛋白-配体复合物预测 | 辅助验证 GABA-蛋白复合物结构 | 可选备用 |
| **ProteinMPNN** | 2022+ | 固定骨架序列设计（无配体意识） | LigandMPNN 的上游基础；用于 ECR 模块的序列优化 | ✅ 已集成于 Foundry |

### 2.2 结构验证与模拟工具

| 工具 | 版本 | 功能 | 本项目使用方式 |
|------|------|------|--------------|
| **OpenMM** | 8.5.0 (2025.10) | GPU 加速全原子 MD，全 GPU 能量最小化 | `11_md_switch.py`：50 ns MD 验证 apo↔holo 构象切换的可逆性和时间尺度 |
| **APBS** | 3.4.1 | Poisson-Boltzmann 静电势求解 | `10_apbs_screen.py`：预测 ECR charge cluster 两态间的界面电位差 ΔΨ |
| **PDB2PQR** | 3.6+ | PDB→PQR 格式转换，分配电荷和半径 | APBS 的前处理步骤 |
| **PyRosetta / Rosetta FixBB** | 2024+ | 固定骨架侧链优化 | ECR charge cluster 植入：在铰链区对侧放置 6–8 个 Arg/Lys |
| **MDTraj / PyEMMA** | 1.10+ / 2.5+ | 轨迹分析、RMSD、聚类、自由能面 | MD 轨迹的构象态分析 |

### 2.3 OECT 器件相关

| 技术/材料 | 最新进展 | 参考 |
|----------|---------|------|
| **PEDOT:PSS** p 型累积模式 | 成熟方案，g_m > 10 mS，商业化 | 标准沟道材料 |
| **NF-vOECT 纳米纤维垂直沟道** | g_m = 57.5 mS，响应 11.7 ms | *Adv. Mater.* 2026 |
| **PEDOT-PC 两性离子抗污** | CRP 检测 0.11 pg/mL，60 秒 | PubMed 40289497, 2025 |
| **SAM-NHS-PEG 栅极功能化** | 标准 Au 栅极蛋白固定化方案 | 已写入 gaba_switch.yaml |
| **离子凝胶栅介质** | 替代水溶液电解质，适合可穿戴 | 成熟方案 |

### 2.4 本项目工具链版本摘要

```
蛋白设计:     RFdiffusion3 (2025.12) → LigandMPNN → RF3 fold → Boltz-2 (2025.06)
ECR 设计:     Rosetta FixBB → APBS 3.4.1 + PDB2PQR
构象验证:     OpenMM 8.5.0 (GPU-accelerated MD)
结合预测:     Boltz-2 (structure + affinity)
器件集成:     PEDOT:PSS / NF-vOECT + Au-SAM-NHS-PEG + PEDOT-PC antifouling
环境:         Conda protein-design, Python 3.12, PyTorch 2.11, Apple M4 Max MPS
```

---

## 三、需要的工作（完整工作分解）

### Phase 0: ECR 模块设计原理建立（计算理论）

| 编号 | 工作 | 输入 | 工具 | 输出 |
|------|------|------|------|------|
| 0.1 | ECR 设计规则建模 | Debye 长度公式 + 蛋白几何约束 | 解析计算 + Python | ECR 设计规则文档：charge cluster 距 C-端 ≤4nm (apo) / ≤2nm (holo)，位移 ≥1.5nm |
| 0.2 | 界面电位模型验证 | Gouy-Chapman-Stern 模型 | APBS + 自建电极表面模型 | ΔΨ vs. charge cluster 距离曲线，确认 1.5nm 位移 → 30–50 mV |

### Phase 1: 计算设计全链条 ← **当前 Pipeline 已具备核心能力**

| 编号 | 工作 | 输入 | 工具 | 输出 | Pipeline 脚本 |
|------|------|------|------|------|---------------|
| 1.1 | GABA 配体准备 | GABA SMILES/PDB | RDKit + OpenBabel | `data/ligands/gaba.pdb` | `01_prep_ligands.py` ✅ |
| 1.2 | RFd3 GABA switch 骨架生成 | `gaba_binder_rfd3.json` + 双态约束 | RFdiffusion3 | 500 个骨架 PDB | `02_run_rfd3.py` ✅ |
| 1.3 | LigandMPNN 序列设计 | 500 骨架 + GABA 口袋 | LigandMPNN | 4000 序列（8/骨架）| `03_run_ligandmpnn.py` ✅ |
| 1.4 | RF3 结构验证 + 筛选 | 4000 序列 | RF3 fold | TOP-100（pLDDT≥85, pTM≥0.7） | `04_run_af2_screen.py` ✅ |
| 1.5 | Boltz-2 apo/holo 双态预测 | TOP-100 + GABA | Boltz-2 | 两态结构 + ΔG_bind | `05_run_boltz2.py` ⚠️ 待实现 |
| 1.6 | **ECR charge cluster 植入** | TOP-50 骨架 | Rosetta FixBB | 铰链区对侧加入 6-8 Arg/Lys | `09_ecr_design.py` 🆕 |
| 1.7 | APBS 界面电位筛选 | apo/holo PDB | APBS + PDB2PQR | ΔΨ > 20 mV 的设计 → TOP-20 | `10_apbs_screen.py` 🆕 |
| 1.8 | MD 构象切换验证 | TOP-20 apo 态 PDB | OpenMM 8.5 | 50 ns 轨迹 → 确认可逆切换 | `11_md_switch.py` 🆕 |
| 1.9 | 综合排名 | 所有指标 | 加权排名 | **TOP-5 GABA switch 蛋白** | `07_rank_designs.py` ✅ (需扩展权重) |
| 1.10 | Aβ42 trap 同流程 | `ab42_binder_rfd3.json` | 同上 | **TOP-5 Aβ42 trap 蛋白** | 同上 |

### Phase 2: 实验验证——蛋白层面

| 编号 | 工作 | 方法 | 预期结果 | 关键指标 |
|------|------|------|---------|---------|
| 2.1 | 基因合成 + 密码子优化 | CRO（GenScript） | 10 GABA + 10 Aβ42 基因 | — |
| 2.2 | E. coli 表达 + 纯化 | BL21(DE3), Ni-NTA + SEC | 可溶表达率 ≥50% | 纯度 >95%, 产率 >10 mg/L |
| 2.3 | 热稳定性 | nanoDSF | **T_m > 60°C** | 热稳定性远超天然抗体(~50°C) |
| 2.4 | GABA 结合亲和力 | ITC / MST | **K_d < 1 μM** | 比 GABA_B 受体亲和力可比 |
| 2.5 | GABA 选择性 | SPR（vs Glu/Gly/Ala/DA） | **选择性 >100×** | 口袋尺寸+电荷互补排斥 |
| 2.6 | 构象变化验证 | SEC-SAXS / HDX-MS | **ΔRMSD > 5 Å（apo↔holo）** | 证明双态切换确实发生 |
| 2.7 | 高分辨结构 | X-ray / Cryo-EM | apo+holo 两态原子级结构 | 与计算设计对比验证 |
| 2.8 | ECR 电荷分布验证 | Zeta 电位 + APBS 对比 | apo/holo 两态 zeta 电位差异 >15 mV | 验证 ECR 模块功能 |

### Phase 3: 实验验证——器件层面

| 编号 | 工作 | 方法 | 预期结果 | 关键指标 |
|------|------|------|---------|---------|
| 3.1 | Au 栅极蛋白功能化 | SAM(11-MUA) → NHS/EDC → PEG4 → Protein C-term | 表面覆盖 >10¹² /cm² | QCM-D 验证 |
| 3.2 | OECT 基线电学表征 | I-V 特性 + 转移曲线 + g_m 测量 | g_m > 10 mS | 裸栅 vs 功能化栅 |
| 3.3 | **GABA 剂量响应** | 标准溶液 1 pM → 100 μM | **LOD < 1 nM，动态范围 >5 decades** | 核心数据 Fig. 3 |
| 3.4 | **ECR-mutant 阴性对照** | charge cluster → Ala 突变体 | **无信号响应（ΔI_D < noise）** | 证明信号来自 ECR 而非非特异 |
| 3.5 | 选择性验证（器件上） | Glu/Gly/DA/AA 混合液 | 选择性比 >100× | Fig. 3 子图 |
| 3.6 | 响应时间 | 脉冲进样 + 实时 I_D 监测 | **t_90 < 60 s** | 满足床旁实时需求 |
| 3.7 | 稳定性 | 72h 连续监测 | 基线漂移 <5%/h | 长期使用可靠性 |
| 3.8 | Aβ42 trap OECT | 同一器件平台 + Aβ42 trap 蛋白 | LOD < 0.1 pM | 平台通用性 Fig. 4 |

### Phase 4: 临床概念验证

| 编号 | 工作 | 样本 | 预期结果 |
|------|------|------|---------|
| 4.1 | GABA-CSF 检测 | 癫痫患者 CSF（IRB 审批） | GABA 浓度与发作频率相关 (r > 0.7) |
| 4.2 | Aβ42-CSF/血浆检测 | AD 患者 vs 健康对照 | AUC > 0.90 区分 AD |
| 4.3 | 与金标准对比 | HPLC-MS (GABA) / Lumipulse (Aβ42) | Pearson r > 0.90 |

---

## 四、预期结果总览

### 4.1 核心 Figure（Nature 投稿格式）

```
Fig. 1  PMEI 概念 + ECR 原理
├── (a) 三个领域的 gap 和 PMEI 如何填补
├── (b) ECR charge relay 两态示意图
├── (c) 界面电位 ΔΨ vs. charge cluster 距离（APBS 计算）
└── (d) OECT 信号转导原理：ΔΨ → ΔV_G,eff → ΔI_D

Fig. 2  GABA Switch 蛋白设计与验证
├── (a) RFd3 设计 pipeline 概览
├── (b) 计算预测结构 vs 实验晶体结构叠合（RMSD < 1.5 Å）
├── (c) ITC 滴定曲线 → K_d < 1 μM
├── (d) SPR 选择性面板：GABA >> Glu > Gly ≈ baseline
└── (e) SAXS：apo 态 R_g vs holo 态 R_g 变化 ≥10%

Fig. 3  OECT GABA Biosensor 性能
├── (a) 剂量响应曲线：ΔI_D/I_0 vs [GABA]，LOD < 1 nM
├── (b) ECR-mutant 对照：无信号（proof of ECR mechanism）
├── (c) 选择性雷达图：GABA vs 5 种干扰物
├── (d) 响应动力学：t_90 < 60 s
└── (e) 72h 稳定性

Fig. 4  平台通用性：Aβ42 Trap OECT
├── (a) Aβ42 trap 蛋白设计（β-strand capture）
├── (b) Aβ42 寡聚体剂量响应：LOD < 0.1 pM
├── (c) 单体 vs 寡聚体 vs 纤维选择性
└── (d) AD 患者 vs 健康对照 CSF 样本 ROC 曲线（AUC > 0.90）
```

### 4.2 预期核心数值结果

| 指标 | GABA Switch | Aβ42 Trap | 对比现有最佳 |
|------|-------------|-----------|-------------|
| **LOD** | < 1 nM | < 0.1 pM | HPLC-MS: ~10 nM; Lumipulse: ~pM |
| **选择性** | >100× vs Glu/Gly | >50× vs monomer/fibril | 天然抗体: 10–50× |
| **响应时间** | < 60 s | < 120 s | HPLC-MS: >30 min |
| **热稳定性** | T_m > 60°C | T_m > 65°C | 抗体: ~50°C |
| **动态范围** | 1 nM – 100 μM | 0.1 pM – 10 nM | 可比或更宽 |
| **K_d** | < 1 μM | < 100 nM | 依靶标而定 |
| **设计精度** | RMSD < 1.5 Å (计算 vs 实验) | RMSD < 2.0 Å | Baker Lab 标准: ~1 Å |

### 4.3 论文 Claim 矩阵

| Claim | 支撑数据 | 对照实验 |
|-------|---------|---------|
| "首次实现 de novo 蛋白作为电子器件的分子-电学界面" | Fig. 1+3+4 全链条 | 文献空白确认 |
| "ECR 是信号来源而非非特异性吸附" | Fig. 3b ECR-mutant 无信号 | Ala-mutant 内参 |
| "构象变化驱动界面电位变化" | Fig. 2e SAXS + Fig. 1c APBS | apo vs holo 静电势面对比 |
| "平台可编程——更换口袋即可检测新靶标" | Fig. 3 vs Fig. 4 两个靶标共享框架 | 同一 ECR + 不同识别面 |
| "亚纳摩尔级灵敏度" | Fig. 3a 剂量响应 | 三次独立实验误差棒 |

---

## 五、工作量与进度预估

```
Phase 0  ECR 理论 ···················|████|·····························  ~2 周
Phase 1  计算设计 ···················|████████████|·····················  ~8 周
  ├── 1.1–1.4  现有 Pipeline 执行 ··|████|
  ├── 1.5–1.8  新增模块开发+运行 ···|····████████|
  └── 1.9–1.10 排名+Aβ42 方向 ·····|········████|

Phase 2  蛋白实验 ···················|····················████████████|·  ~12 周
  ├── 2.1–2.2  合成+表达 ···········|····················████|
  ├── 2.3–2.5  功能表征 ············|························████|
  └── 2.6–2.7  结构表征 ············|····························████|

Phase 3  OECT 器件 ··················|································████████████|  ~12 周
  ├── 3.1–3.2  器件制备 ············|································████|
  ├── 3.3–3.5  传感性能 ············|····································████|
  └── 3.6–3.8  稳定性+Aβ42 ········|········································████|

Phase 4  临床验证+论文 ··············|····················································████████|  ~8 周
```

---

## 六、当前 Pipeline 完成度

```
已实现 (✅):                           待实现 (🆕):
┌────────────────────────┐             ┌────────────────────────┐
│ 01_prep_ligands.py     │             │ 05_run_boltz2.py       │
│ 02_run_rfd3.py         │             │ 06_rosetta_ddg.py      │
│ 03_run_ligandmpnn.py   │             │ 08_codon_optimize.py   │
│ 04_run_af2_screen.py   │             │ 09_ecr_design.py       │
│ 07_rank_designs.py     │             │ 10_apbs_screen.py      │
│ download_checkpoints.sh│             │ 11_md_switch.py        │
│ check_downloads.sh     │             │ 12_analyze_results.py  │
│                        │             │                        │
│ gaba_switch.yaml       │             │ ecr_design_rules.yaml  │
│ ab_trap.yaml           │             │                        │
│ gaba_binder_rfd3.json  │             │                        │
│ ab42_binder_rfd3.json  │             │                        │
└────────────────────────┘             └────────────────────────┘
    7 个脚本/文件                           7 个脚本/文件
```

**结论：计算设计核心链条已完成约 50%，ECR/APBS/MD 模块是实现 PMEI 概念的关键增量。**

---

*Generated: 2026-04-14 | Project: oect-protein-design*
*核心科学问题: Programmable Molecular-Electronic Interface (PMEI)*
*可用工具: RFd3 + LigandMPNN + RF3 + Boltz-2 + OpenMM 8.5 + APBS 3.4 + PEDOT:PSS OECT*
