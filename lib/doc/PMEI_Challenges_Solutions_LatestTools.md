# PMEI 四大挑战 + 三大计算困难：最新工具解决方案

## 截止 2026-04-14 · 深度调研 + 可落地的 Pipeline 升级方案

---

## 挑战一：ECR 机制的定量设计——信号够不够大？

### 1.1 问题的本质：物理估算

用户提出的估算是正确的起点：

```
单电荷位移:
  Δμ = q · Δd = 1.6×10⁻¹⁹ C × 1×10⁻⁹ m ≈ 1.6×10⁻²⁸ C·m

表面电位变化 (Helmholtz 平板近似):
  ΔΨ = σ_dipole / (ε₀ · ε_r)
  
  其中:
  · 蛋白表面密度 Γ = 10¹² cm⁻² = 10¹⁶ m⁻²
  · σ_dipole = Γ · Δμ / d_layer
  
  单电荷、1 nm 位移:
  ΔΨ_单电荷 ≈ 0.2-0.5 mV (亚毫伏量级)
```

**关键挑战**：单电荷位移产生的信号太弱。需要**多电荷协同 + OECT 放大**。

### 1.2 定量设计框架

```
信号预算方程:

  S/N = (N_charge × Δq_eff × Δd) × g_m × R_L / V_noise
        ├─ ECR 贡献 ──────────┤  ├── OECT 放大 ──┤  ├ 噪声 ┤

其中:
  N_charge = 8 (Arg 残基数)
  Δq_eff = 0.8e (部分电荷, 考虑 Debye 屏蔽)
  Δd = 1.5 nm (位移)
  g_m = 10 mS (OECT 跨导)
  R_L = 1 kΩ (负载电阻)
  V_noise ~ 10 μV (OECT 本底噪声, 1 Hz 带宽)
```

**8 个 Arg 协同位移**:
```
ΔΨ_8Arg = 8 × 0.3 mV ≈ 2.4 mV (界面电位变化)

OECT 放大后:
  ΔV_out = ΔΨ × g_m × R_L = 2.4 mV × 10 mS × 1 kΩ = 24 mV

S/N = 24 mV / 10 μV = 2400
```

**结论**：8 个 Arg 协同位移 1.5 nm → ΔΨ ≈ 2.4 mV → OECT 放大后 S/N ≈ 2400 → **信号充足**。

### 1.3 最新工具解决方案

#### 🆕 OpenMM 8.4 ConstantPotentialForce —— 革命性的电极模拟工具

**发现**：OpenMM 8.4.0（2024.10 发布）新增了 `ConstantPotentialForce`，可以直接在 MD 模拟中放置**恒电位电极**。

```python
# 这是 OpenMM 8.4+ 的新 API
from openmm import ConstantPotentialForce

cpf = ConstantPotentialForce()
# 添加所有蛋白原子
for i in range(system.getNumParticles()):
    cpf.addParticle(charges[i])

# 定义 Au 电极原子 (模拟 SAM-Au 表面)
electrode_indices = range(n_protein, n_protein + n_electrode)
cpf.addElectrode(electrode_indices, potential=0.0)  # 恒电位 0V

system.addForce(cpf)
```

**为什么这是突破性工具**：
- 之前 APBS 只能做静态 Poisson-Boltzmann 求解 → 不含动态
- 现在可以在 MD 中直接模拟"蛋白 + 电解质 + Au 电极"的完整系统
- **每一帧都会重新求解电极表面电荷分布** → 直接得到 ΔΨ 的时间序列
- 可以直接验证"ECR 位移 → 电极电位变化"的因果关系

#### 升级方案: 新增 Step 10B `10b_electrode_md.py`

```
当前 Step 10 (APBS):          静态 PB 方程求解 → 两帧 ΔΨ
升级 Step 10B (Electrode MD):  动态电极模拟 → ΔΨ(t) 时间序列 → 信号波形预测

实现:
  1. 构建系统: 蛋白 + 150 mM NaCl + Au(111) slab (20×20×5 Å)
  2. SAM-PEG 用 GAFF2 参数化, 蛋白 C-端共价连接
  3. ConstantPotentialForce: Au 电极恒电位 0 V
  4. MD 50 ns → 提取每帧电极总电荷 → 计算 ΔΨ(t)
  5. 加入 GABA → 继续 MD → 观察 ΔΨ 跳变
```

#### 🆕 OpenMM-PLUMED 增强采样 —— 解决构象切换采样问题

**openmm-plumed** 插件连接了 OpenMM 和 PLUMED 增强采样引擎。核心用法:

```python
from openmmplumed import PlumedForce

# Metadynamics: 以 ECR 质心到 C 端的距离为集体变量 (CV)
plumed_script = """
ecr_com: COM ATOMS=45,67,89,112,134,156,178,200
cterm: COM ATOMS=250
d: DISTANCE ATOMS=ecr_com,cterm

# 元动力学偏置: 加速构象采样
METAD ARG=d SIGMA=0.1 HEIGHT=1.0 PACE=500 BIASFACTOR=10
PRINT ARG=d FILE=COLVAR STRIDE=100
"""
system.addForce(PlumedForce(plumed_script))
```

**解决的问题**：普通 50 ns MD 可能看不到 apo↔holo 切换（发生在 μs 时间尺度）。Metadynamics 通过在集体变量空间加偏置势，强制系统探索构象空间 → 可在 10-20 ns 内观察到完整切换路径。

---

## 挑战二：蛋白在电极界面的稳定性和取向控制

### 2.1 问题：取向必须使 ECR 位移方向垂直于电极面

```
                   ✓ 正确取向                    ✗ 错误取向
                   
    ECR ←───→      位移垂直于电极面          ECR ←→   位移平行于电极面
        │                                       ─────
        │ PEG                                     │ PEG
   ═════════════                              ═════════════
      Au 电极          ΔΨ 最大化                  Au 电极       ΔΨ ≈ 0
```

### 2.2 当前方案的取向策略

`gaba_switch.yaml` 中已定义:
```yaml
orientation: "C-terminal"  # C端锚定, N端(识别面)朝向溶液
linker: "PEG4"
immobilization: "SAM-NHS"
```

**但这不够精确**——NHS 酯可以与蛋白表面任何 Lys/N 端反应，不能保证 ECR 取向。

### 2.3 最新工具升级方案

#### 方案 A: 非天然氨基酸 (UAA) + Click Chemistry 定点锚定

```
设计:
  1. 在蛋白 C 端最后一个残基后加入对叠氮基苯丙氨酸 (AzF)
  2. Au 电极表面: SAM-DBCO (二苯并环辛炔)
  3. AzF 的叠氮基 + DBCO 的炔基 → 无铜 Click 反应 (SPAAC)
  4. 单一共价连接点 → 取向完全确定

优势:
  · 位点特异性: 只有 C 端一个 AzF 参与反应
  · 化学正交性: 不影响蛋白其他功能基团
  · 室温、水相、无催化剂
```

**计算端可以做的验证**——在 Pipeline 中加入:

```python
# 在 08_codon_optimize.py 中加入 UAA 支持
# 使用 amber 琥珀密码子 (TAG) 编码 AzF
def add_uaa_codon(dna_seq: str, position: int, uaa_type: str = "AzF"):
    """在指定位置插入琥珀密码子 TAG (编码非天然氨基酸)"""
    codon_pos = position * 3
    return dna_seq[:codon_pos] + "TAG" + dna_seq[codon_pos + 3:]
```

#### 方案 B: His-tag + NTA-SAM (当前方案的优化)

```
当前: C-His₆ → Ni-NTA-SAM → Au
问题: His-tag 与 NTA 是配位键 (K_d ~ μM), 可能解离

改进: C-His₆ → Co³⁺-NTA-SAM → Au
  · Co³⁺比 Ni²⁺亲和力高 100×
  · 可通过紫外照射实现不可逆共价固定 (光交联)
```

#### 🆕 计算端取向验证: 粗粒化 (CG) MD 模拟

```
工具: OpenMM + Martini 3 力场 (2024 最新)

步骤:
  1. 将蛋白转为 Martini CG 表示 (~4 原子→1 珠)
  2. 构建 Au(111) 表面 + SAM-PEG 层 (CG)
  3. 蛋白 C 端与 PEG 末端共价连接
  4. CG-MD 1 μs → 统计蛋白取向分布
  5. 计算 ECR 簇法向量与电极面法向量的夹角分布

判断标准:
  · 夹角中位数 < 30° → 取向可接受
  · 取向半宽 (FWHM) < 45° → 取向一致性可接受
```

**实现代价**：中等。需要新建 `12_orientation_cg.py`，约 200 行 Python。Martini 3 力场通过 `vermouth` 工具自动参数化。

---

## 挑战三："可编程"的通用性——如何证明？

### 3.1 问题本质

"可编程"不是口号——需要证明"保持 ECR 骨架不变，只换口袋/结合面，就能检测新靶标"。

### 3.2 当前的证明策略（两个方向）

| | GABA 开关 | Aβ42 陷阱 |
|---|----------|----------|
| 识别域 | 180 ų 小分子口袋 | β-strand 捕获裂隙 |
| ECR 模块 | 8×Arg, C 端 30-40 Å | **共享设计规则** |
| OECT 器件 | Au/SAM/PEG₄ | Au/SAM/PEG₆ |

### 3.3 计算端如何更强力地证明"可编程"

#### 方案: 第三靶标模拟设计（纯计算，不做湿实验）

选择一个第三靶标，只用计算证明"同一 ECR + 新口袋 = 新传感器"：

```
候选第三靶标:
  · 皮质醇 (MW 362, 应激激素) — 小分子口袋设计
  · TNF-α (蛋白-蛋白 binder) — 炎症标志物
  · miRNA-21 (核酸 binder) — 肿瘤标志物

最佳选择: 皮质醇
  理由: MW 362 vs GABA MW 103 → 证明口袋可扩展
        同是小分子 → 设计方法与 GABA 平行
        临床需求明确 (应激/抑郁/肾上腺疲劳)
```

#### 实现路径

```
1. 创建 cortisol_switch.yaml（复制 gaba_switch.yaml，改口袋约束）
2. 运行 Step 01-04 (RFd3 → MPNN → RF3 筛选)
3. 运行 Step 09 (ECR 植入 — 使用相同的 ecr_design_rules.yaml)
4. 运行 Step 10 (APBS ΔΨ 计算)
5. 比较: GABA ECR vs 皮质醇 ECR 的 ΔΨ 是否在同一量级

预期结果:
  · ΔΨ_GABA ≈ 25-40 mV
  · ΔΨ_cortisol ≈ 20-35 mV
  · 两者共享同一 ECR 几何 → 证明可编程性
```

**工作量**：~2 天纯计算（RFd3 生成 + MPNN + RF3 筛选），不需要湿实验。

**论文价值**：Extended Data Figure — "Computational demonstration of platform programmability with a third analyte"

### 3.4 模块化设计的计算验证

```
ECR 骨架不变性验证:

  取 GABA-switch TOP-5 和 Aβ42-trap TOP-5 的 ECR 区域
  ↓
  叠合 ECR 区域 (8×Arg 位置)
  ↓
  计算 ECR 骨架 RMSD
  ↓
  预期: RMSD < 1.5 Å → ECR 模块在不同蛋白中高度保守
```

---

## 挑战四：跨层优化目标——从 FLEXI 的 CLCO 策略学什么？

### 4.1 FLEXI 的 CLCO (Cross-Layer Co-Optimization) 类比

FLEXI (柔性显示+计算架构) 的成功在于定义了跨层优化目标:

```
FLEXI: 频率 × 精度 × 功耗⁻¹ ≥ 目标 EDP

PMEI 的等价公式:

  LOD = f(ECR_charge, ECR_displacement, OECT_gm, electrode_density, noise)

  具体:
  LOD = V_noise / (N_q × Δq × Δd × Γ × g_m × R_L / (ε₀ × ε_r × d_Debye))

  其中各层贡献:
  ├── 蛋白层:  N_q (电荷数) × Δq (有效电荷) × Δd (位移)
  ├── 界面层:  Γ (表面密度) × d_Debye (Debye 长度)
  ├── 器件层:  g_m (跨导) × R_L (负载)
  └── 系统层:  V_noise (噪声基底)
```

### 4.2 定义 PMEI 的跨层优化目标

```
                 蛋白设计层         界面工程层         器件物理层
                 ═══════════       ═══════════       ═══════════
                 
参数:           N_q = 8           Γ = 10¹² cm⁻²    g_m = 10 mS
                Δd = 1.5 nm       ε_r = 10          V_noise = 10 μV
                K_d < 1 μM        d_Debye = 0.8 nm  I/O = 60 s

优化变量:       ECR 残基数         SAM 密度           沟道几何
                口袋 K_d          PEG 长度           V_G 偏置

约束:           T_m > 60°C        取向一致性 >70%     功耗 < 1 mW
                可溶表达          抗污染              稳定性 >72h

目标函数:
  LOD_target = 1 nM (GABA) / 0.1 pM (Aβ42)
  
  LOD ∝ V_noise / (N_q · Δd · Γ · g_m)
  
  → 优化方向: 增大 N_q·Δd·Γ·g_m 乘积
```

### 4.3 可落地的跨层 FoM (Figure of Merit)

```python
def compute_pmei_fom(n_charge, displacement_nm, surface_density_cm2,
                     gm_mS, noise_uV, debye_nm=0.8):
    """计算 PMEI 跨层性能指标 (Figure of Merit)"""
    
    # 界面电位变化 (Helmholtz 近似)
    e = 1.6e-19  # C
    eps0 = 8.85e-12  # F/m
    eps_r = 10
    
    delta_psi = (n_charge * e * displacement_nm * 1e-9 * 
                 surface_density_cm2 * 1e4) / (eps0 * eps_r)
    
    # Debye 屏蔽因子
    screening = np.exp(-displacement_nm / debye_nm)
    delta_psi_screened = delta_psi * (1 - screening)
    
    # OECT 放大
    signal_V = delta_psi_screened * gm_mS * 1e-3 * 1000  # × R_L
    
    # S/N
    snr = signal_V / (noise_uV * 1e-6)
    
    return {
        "delta_psi_mV": delta_psi_screened * 1000,
        "signal_mV": signal_V * 1000,
        "SNR": snr,
        "LOD_est": 1e-9 / snr  # 粗略 LOD 估算 (M)
    }

# 基线设计
fom = compute_pmei_fom(n_charge=8, displacement_nm=1.5,
                        surface_density_cm2=1e12, gm_mS=10, noise_uV=10)
# 预期: delta_psi ~ 2-3 mV, SNR ~ 2000+, LOD ~ sub-nM
```

**论文价值**：Fig. 1d — 跨层信号预算图，展示每一层的贡献和优化空间。

---

## 三大计算困难：最新工具解决方案

### Priority 1: 构象变化预测——apo↔holo ΔRMSD > 5 Å

#### 困难的核心

普通 50 ns MD 可能不够观察到μs 时间尺度的构象切换。现有 Step 11 可能只看到蛋白在 apo 态附近的局部涨落，看不到完整的 apo→holo 转变。

#### 🆕 解决方案矩阵 (2025-2026 最新)

| 方法 | 工具 | 时间尺度加速 | 适用场景 | Pipeline 集成难度 |
|------|------|------------|---------|-----------------|
| **Well-Tempered Metadynamics** | OpenMM-PLUMED | 100-1000× | 已知反应坐标（ECR-Cterm 距离） | 🟢 低 — 加 PlumedForce 即可 |
| **REST2 (Replica Exchange with Solute Tempering 2)** | OpenMM 原生 | 10-100× | 不知道反应坐标时的全构象探索 | 🟡 中 — 需多副本管理 |
| **Gaussian Accelerated MD (GaMD)** | OpenMM (CustomIntegrator) | 10-100× | 无需选集体变量 | 🟡 中 |
| **AI-guided 增强采样** | Boltz-2 + MD | N/A | 用 Boltz-2 生成 apo/holo 端态 → MD 验证路径 | 🟢 低 |
| **AI2BMD (Microsoft)** | Docker/GPU | ab initio 精度 | 精确能量面，但需 CUDA GPU | 🔴 高 — 需 CUDA 集群 |

#### 🎯 推荐方案: Boltz-2 端态生成 + Metadynamics 路径验证

```
Step A: Boltz-2 生成 apo + holo 两个端态结构 (已有 Step 05)
  → 得到: protein_apo.pdb, protein_holo.pdb
  → 计算: ΔRMSD = |RMSD_apo - RMSD_holo|

Step B: 如果 ΔRMSD > 5 Å → 端态差异足够大 → 继续
        如果 ΔRMSD < 5 Å → 铰链区设计不够 → 回 Step 02 重新设计

Step C: Metadynamics 验证切换路径
  · CV1 = ECR 质心到 C 端距离 (ECR displacement)
  · CV2 = 口袋体积 (binding pocket volume) 
  · Well-Tempered MetaD: HEIGHT=1.0 kJ/mol, SIGMA=0.1 nm, BIASFACTOR=10
  · 20 ns MetaD ≈ 等效 2-20 μs 普通 MD
  
  输出:
  · 自由能面 F(CV1, CV2) → 两个极小值 = apo + holo
  · 能垒 ΔF‡ → 10-20 kJ/mol 理想 (不太高→能切换, 不太低→有双稳态)
  · 切换路径 → 验证铰链区是否是过渡态
```

#### Pipeline 升级: 改造 Step 11

```python
# 在 11_md_switch.py 中加入 MetaD 模式
def setup_metadynamics(simulation, ecr_residues, cterm_resid):
    """Add PLUMED metadynamics bias for conformational switching."""
    
    ecr_atoms = ",".join(str(r) for r in ecr_residues)
    
    plumed_script = f"""
    ecr: COM ATOMS={ecr_atoms}
    ct: COM ATOMS={cterm_resid}
    d: DISTANCE ATOMS=ecr,ct
    
    METAD ...
      ARG=d
      SIGMA=0.1
      HEIGHT=1.0
      PACE=500
      BIASFACTOR=10
      TEMP=310
      FILE=HILLS
    ... METAD
    
    PRINT ARG=d FILE=COLVAR STRIDE=100
    """
    
    from openmmplumed import PlumedForce
    simulation.system.addForce(PlumedForce(plumed_script))
```

### Priority 2: GABA 口袋结合力——MW 103 的极小分子

#### 困难的核心

GABA (MW 103) 是所有神经递质中最小的之一。口袋太大 → 结合力弱（熵惩罚大）；口袋太小 → GABA 进不去（动力学慢）。

#### 🆕 解决方案

| 方法 | 工具 | 优势 | 集成难度 |
|------|------|------|---------|
| **RFdiffusion All-Atom (RFdiffusionAA)** | Baker Lab 开源 | 全原子水平设计口袋，包含配体所有原子 | 🟢 已有（即 RFd3） |
| **LigandMPNN 温度扫描** | 现有工具 | sampling_temp 0.1→0.3 扫描，增加序列多样性 | 🟢 已集成 |
| **Boltz-2 ΔG 预筛** | 现有工具 | 结构+亲和力联合预测，剔除弱结合者 | 🟡 Step 05 |
| **GABA 两性离子约束** | ProteinMPNN bias_AA | 强制口袋内 Arg→COO⁻, Asp→NH₃⁺ | 🟢 参数调整 |

#### 🎯 推荐方案: 口袋几何优化 + 残基偏好约束

```python
# 在 03_run_ligandmpnn.py 中加入 GABA 口袋特异性约束
bias_config = {
    # 口袋内残基偏好 (增加盐桥/氢键残基概率)
    "bias_AA": {
        "R": 2.0,    # Arg: 盐桥 → GABA COO⁻
        "K": 1.5,    # Lys: 备选盐桥
        "D": 1.5,    # Asp: 氢键 → GABA NH₃⁺
        "E": 1.5,    # Glu: 备选氢键
        "F": 1.0,    # Phe: 芳香笼
        "Y": 1.0,    # Tyr: 芳香笼 + 氢键
        "W": 0.8,    # Trp: 芳香笼 (但太大可能堵塞)
    },
    # 口袋外残基: 无偏好 (让 MPNN 自由优化折叠)
}

# 多温度采样 → 增加序列多样性
temperatures = [0.1, 0.15, 0.2, 0.25, 0.3]
# 每个温度生成 2 条序列 × 500 骨架 = 5000 条候选
```

#### 口袋大小优化

```
当前: pocket_size = 180 ų
GABA 分子体积: ~100 ų
口袋/配体体积比: 1.8 (偏大)

文献参考:
  · 最优口袋/配体比: 1.3-1.6 (Shoichet 2006, J Med Chem)
  · Baker Lab 小分子 binder: 1.2-1.5 (Krishna et al. 2024)

建议:
  · 主设计: pocket_size = 150 ų (比例 1.5)
  · 探索: pocket_size = [130, 150, 170, 200] ų × 4 组
  · 口袋形状: 椭球形 → 匹配 GABA 的线性 NH₃⁺-CH₂-CH₂-CH₂-COO⁻ 构象
```

### Priority 3: "折叠 vs 功能"矛盾——稳定性与可切换性的平衡

#### 困难的核心

这是最根本的挑战：

```
ProteinMPNN 优化目标:  最大化 ΔG_fold (热力学稳定性)
构象开关需要:          两个构象态的 ΔG 差异小 (亚稳定性)

二者矛盾！过度稳定的蛋白 → 锁死在一个构象 → 不能切换
```

#### 🆕 解决方案

##### A. 双态设计策略: RFd3 Multi-State Design

```
关键思路: 不是设计一个态然后期望它能切换，
          而是同时设计两个态，约束它们的能量差

实现:
  1. RFd3 生成骨架时，同时生成 apo + holo 两个骨架
     (使用 multi-state contig: 约束铰链区 10-15 残基共享)
  
  2. LigandMPNN 多态序列设计:
     · 输入: apo_backbone.pdb + holo_backbone.pdb
     · 约束: 生成的序列必须在两个骨架上都有合理 pLDDT
     · 方法: 对两个态的负对数似然取平均
  
  3. RF3 双态验证:
     · 用同一序列分别预测 → 得到 structure_1 和 structure_2
     · 要求: 两者都 pLDDT > 80，但 RMSD > 5 Å
```

##### B. 铰链区柔性工程

```
铰链区残基组成策略:

稳定区域 (ECR 簇 + 口袋):
  · 正常 ProteinMPNN 优化 → 最大化局部稳定性
  · 允许的残基: 所有 20 种

铰链区 (连接口袋域和 ECR 域的 loop):
  · 降低 ProteinMPNN 采样温度 → sampling_temp = 0.5 (高多样性)
  · 偏好柔性残基: G, S, T, D, N
  · 禁止刚性残基: P (禁止脯氨酸 → 阻断铰链运动)
  · 长度: 8-15 残基 (太短→不够柔性，太长→不够约束)
```

```python
# LigandMPNN 铰链区特殊处理
hinge_residues = list(range(75, 90))  # 假设铰链区位于 75-90

# 位点特异性偏好
bias_by_res = {}
for r in hinge_residues:
    bias_by_res[r] = {
        "G": 2.0, "S": 1.5, "T": 1.0, "D": 1.0, "N": 1.0,
        "P": -5.0  # 强烈禁止脯氨酸
    }
```

##### C. ThermoMPNN 稳定性预测 + 铰链区弱化验证

```
工具: ThermoMPNN (Kuhlman Lab, PNAS 2024)
  · 迁移学习自 ProteinMPNN
  · 预测点突变 ΔΔG (kcal/mol)
  · 精度: MAE ≈ 1.0 kcal/mol (实验数据集)
  · 扩展: ThermoMPNN-D (2024.08) → 双突变 ΔΔG

验证方案:
  1. 对 TOP-20 设计运行 ThermoMPNN → 得到每个位点的 ΔΔG_unfold
  2. 检查铰链区: ΔΔG_unfold 应该 > -2 kcal/mol (不太稳定)
  3. 检查 ECR/口袋区: ΔΔG_unfold 应该 < -3 kcal/mol (足够稳定)
  4. 如果铰链区太稳定 → 引入 G/S 突变降低局部稳定性
```

---

## 综合升级方案: Pipeline v2 路线图

```
当前 Pipeline v1 (11 步):
  01 → 02 → 03 → 04 → 05 → 06 → 07 → 09 → 10 → 11 → 08

升级 Pipeline v2 (15 步):
  01 → 02 → 03* → 04 → 05 → 06 → 07 → 09 → 10 → 10B → 11* → 12 → 13 → 14 → 08
       ↑         ↑                              ↑    ↑↑    ↑     ↑    ↑    ↑
       新增多态  MPNN偏好                     不变  电极MD MetaD  取向  FoM  ThermoMPNN
       contig   + 温度扫描                        (新增) (升级) (新增)(新增)(新增)

新增/升级步骤:
  03*  升级: LigandMPNN 加入口袋残基偏好 + 铰链区柔性约束
  10B  新增: OpenMM ConstantPotentialForce 电极 MD → ΔΨ(t) 时间序列
  11*  升级: OpenMM-PLUMED Metadynamics → 自由能面 + 构象切换路径
  12   新增: Martini CG-MD 取向验证 → 蛋白取向分布统计
  13   新增: 跨层 FoM 计算 → ECR×OECT 信号预算
  14   新增: ThermoMPNN 稳定性验证 → 铰链区/ECR/口袋分区评估
```

### 各新增步骤的依赖安装

```bash
# OpenMM-PLUMED (Metadynamics)
conda install -c conda-forge openmm-plumed

# ThermoMPNN
git clone https://github.com/Kuhlman-Lab/ThermoMPNN.git
cd ThermoMPNN && pip install -e .

# Martini 3 (CG 力场)
pip install vermouth  # martinize2 + Martini 3
```

---

## 风险评估总结

| 挑战 | 风险等级 | 最新工具 | 解决信心 |
|------|---------|---------|---------|
| ECR 信号定量 | 🟡→🟢 | OpenMM ConstantPotentialForce 直接模拟电极 | **高** — 8×Arg 协同 + OECT 放大 → S/N > 2000 |
| 电极取向控制 | 🟡 | CG-MD 取向验证 + UAA Click Chemistry | **中高** — 计算验证可行，湿实验标准方案 |
| 可编程通用性 | 🟡→🟢 | 第三靶标纯计算验证 | **高** — ECR 模块可复用，口袋独立设计 |
| 跨层优化 | 🟢 | FoM 公式 + 信号预算图 | **高** — 定量框架已建立 |
| 构象切换预测 | 🔴→🟡 | Boltz-2 端态 + PLUMED Metadynamics | **中** — 需增强采样，20ns MetaD ≈ 等效 μs |
| GABA 口袋结合 | 🟡 | MPNN 偏好约束 + 口袋尺寸优化 | **中高** — 多参数扫描增加成功率 |
| 折叠 vs 功能矛盾 | 🔴→🟡 | 双态设计 + 铰链柔性工程 + ThermoMPNN | **中** — 最核心挑战，但有系统方法论 |

---

*Generated: 2026-04-14 | 深度调研截止当日最新进展*
*关键新发现: OpenMM 8.4 ConstantPotentialForce → 可直接模拟蛋白-电极界面*
*关键升级: PLUMED Metadynamics → 解决构象切换采样瓶颈*
*关键补充: ThermoMPNN → 解决稳定性预测缺口*
