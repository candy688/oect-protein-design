---
applyTo: "configs/**/*.json, configs/**/*.yaml"
---

# ODesign 配置文件规范

`configs/` 目录下的 ODesign JSON 文件必须直接兼容官方 `input_json_path` 读取方式。当前项目采用**官方列表根节点**格式，而不是自定义的包装对象。

## 强制 schema（JSON）

```json
[
  {
    "name": "gaba_ligand_binding",
    "chains": [
      {"chain_type": "proteinChain", "sequence": "150-300"},
      {"chain_type": "ligand", "smiles": "[NH3+]CCCC(=O)[O-]"}
    ]
  }
]
```

每个 sample 必填字段：

| 字段 | 要求 |
|------|------|
| `name` | 用下划线命名，必须可读 |
| `chains` | 非空列表 |
| `chains[].chain_type` | `proteinChain`、`dnaChain`、`rnaChain` 或 `ligand` |
| `chains[].sequence` | 聚合物链必须提供；支持 `150-300` 或 `A/65-65,20-40` 这类官方语法 |
| `chains[].smiles` | 配体链必须提供合法 SMILES |

常用可选字段：

| 字段 | 作用 |
|------|------|
| `ref_file` | 参考 PDB/mmCIF |
| `motif_scaffolding` | 启用 motif scaffolding |
| `hotspot` | 例如 `A/65,A/130` |
| `partial_diff` | 例如 `B/65-149` |
| `center_method` | `hotspot_center`、`global_center`、`usr_provide_center` |
| `condition_atom` | 细粒度冻结原子 |

## 关键约束

1. **GABA 必须使用两性离子态**：`[NH3+]CCCC(=O)[O-]`。
2. **路径必须为项目内相对路径**，禁止绝对路径。
3. **motif scaffolding 的残基编号必须来自真实模板文件**。
4. **自由设计段长度必须支撑 150 – 300 aa 的目标范围**。
5. **运行参数不写进 JSON**：`seeds`、`N_sample`、`invfold_topk` 由 `/Users/lisa/oect-protein-design/scripts/02_odesign.py` 管理。

## 验证

每次修改 JSON 后运行：

```bash
python /Users/lisa/oect-protein-design/scripts/validate_config.py /Users/lisa/oect-protein-design/configs/<file>.json
```

该脚本会检查 JSON 根结构、链类型、GABA SMILES、PDB 参考路径、`hotspot` 与 `partial_diff` 残基编号，以及 free-segment 语法。
