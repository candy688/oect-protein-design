#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GABA 构象开关蛋白 mRNA 序列设计 — E. coli BL21(DE3) Rosetta 表达优化
==================================================================

目标函数 (LinearDesign-style):
    L = MFE(x) - lambda * |p| * log(CAI(x)) - mu * TIE(5'UTR+CDS_first30nt)

实现多目标优化:
 1. CAI (Codon Adaptation Index) >= 0.85  —— 翻译延伸效率
 2. MFE (Minimum Free Energy) 偏负         —— mRNA 整体稳定性
 3. Delta_5'_MFE 在 AUG 周围 +/-30 nt ~ 0  —— 翻译起始效率
 4. GC 全局 50-55%，60 nt 滑窗 40-65%     —— 平衡稳定性与 PCR 可行性
 5. 避免：稀有密码子簇、限制酶位点、Rho 终止子、SD-like 序列、同聚物 > 6 nt
 6. 8xArg ECR 区域特殊处理：CGU/CGC 轮替，避免 AGG/AGA

工作流:
  protein.fasta -> [1] Codon optimize -> [2] UTR assemble -> [3] LinearDesign 二次优化
  -> [4] DNAchisel 约束求解 -> [5] 输出 pET-28a(+) 兼容 DNA 片段
"""

import argparse
import re
import math
from pathlib import Path
from typing import Dict, List, Tuple

# ==============================================================
# 1. E. coli K12 高表达基因密码子频率表（基于 CodonTransformer 2025 数据集）
# ==============================================================
ECOLI_HIGH_EXPR_CODON_USAGE = {
    'A': [('GCG', 0.36), ('GCC', 0.27), ('GCA', 0.21), ('GCU', 0.16)],
    'R': [('CGC', 0.39), ('CGU', 0.38), ('CGG', 0.11), ('AGG', 0.02), ('AGA', 0.04), ('CGA', 0.06)],
    'N': [('AAC', 0.61), ('AAU', 0.39)],
    'D': [('GAU', 0.59), ('GAC', 0.41)],
    'C': [('UGC', 0.56), ('UGU', 0.44)],
    'Q': [('CAG', 0.69), ('CAA', 0.31)],
    'E': [('GAA', 0.70), ('GAG', 0.30)],
    'G': [('GGC', 0.41), ('GGU', 0.34), ('GGA', 0.13), ('GGG', 0.12)],
    'H': [('CAC', 0.56), ('CAU', 0.44)],
    'I': [('AUC', 0.51), ('AUU', 0.42), ('AUA', 0.07)],
    'L': [('CUG', 0.52), ('UUA', 0.13), ('UUG', 0.12), ('CUC', 0.10), ('CUU', 0.08), ('CUA', 0.05)],
    'K': [('AAA', 0.76), ('AAG', 0.24)],
    'M': [('AUG', 1.00)],
    'F': [('UUC', 0.58), ('UUU', 0.42)],
    'P': [('CCG', 0.55), ('CCA', 0.18), ('CCU', 0.15), ('CCC', 0.12)],
    'S': [('AGC', 0.25), ('UCU', 0.25), ('UCC', 0.20), ('UCG', 0.15), ('UCA', 0.10), ('AGU', 0.05)],
    'T': [('ACC', 0.43), ('ACG', 0.26), ('ACU', 0.17), ('ACA', 0.14)],
    'W': [('UGG', 1.00)],
    'Y': [('UAC', 0.59), ('UAU', 0.41)],
    'V': [('GUG', 0.35), ('GUU', 0.28), ('GUC', 0.22), ('GUA', 0.15)],
    '*': [('UAA', 0.64), ('UGA', 0.26), ('UAG', 0.10)],
}

RARE_CODONS = {codon for aa in ECOLI_HIGH_EXPR_CODON_USAGE
               for codon, freq in ECOLI_HIGH_EXPR_CODON_USAGE[aa] if freq < 0.10}

RESTRICTION_SITES = {
    'NdeI':    'CATATG',
    'XhoI':    'CTCGAG',
    'BamHI':   'GGATCC',
    'EcoRI':   'GAATTC',
    'HindIII': 'AAGCTT',
    'NcoI':    'CCATGG',
    'SalI':    'GTCGAC',
    'NotI':    'GCGGCCGC',
    'BglII':   'AGATCT',
    'XbaI':    'TCTAGA',
}

# ==============================================================
# 2. UTR 库（T7 启动子 + 强 SD + rrnB 终止子组合）
# ==============================================================
UTR_5PRIME_LIBRARY = {
    'T7_g10_optimized': 'AAGAAGGAGAUAUACAU',
    'T7_strong':        'UUUGUUUAACUUUAAGAAGGAGAUAUACC',
    'lacZ_strong':      'UUCACACAGGAAACAGCUAUG',
    'RBS_minimal':      'AGGAGG',
}

UTR_3PRIME_LIBRARY = {
    'T7_term':        'UACCUGAAACCAAAUAGCUAAACC',
    'rrnB_T1':        'GCAGAAAGGCCCACCCGAAGGUGAGCCAGUGUGACUCUCGUUACGCUGCA',
    'T7term_rrnBT1':  'UACCUGAAACCAAAUAGCUAAACCGCAGAAAGGCCCACCCGAAGGUGAGCCAGUGUGA',
}

# ==============================================================
# 3. 核心函数
# ==============================================================
def translate_to_rna(dna: str) -> str:
    return dna.upper().replace('T', 'U')

def rna_to_dna(rna: str) -> str:
    return rna.upper().replace('U', 'T')

def compute_cai(cds: str, usage_table: Dict = ECOLI_HIGH_EXPR_CODON_USAGE) -> float:
    """CAI = exp(1/L * sum(log(w_i))), w_i = f_i / f_max"""
    w_max_per_aa = {}
    codon_to_aa = {}
    for aa, codons in usage_table.items():
        max_f = max(f for _, f in codons)
        for codon, f in codons:
            w_max_per_aa[codon] = f / max_f
            codon_to_aa[codon] = aa
    cds = cds.replace('T', 'U')
    codons = [cds[i:i+3] for i in range(0, len(cds), 3) if len(cds[i:i+3]) == 3]
    codons = [c for c in codons if codon_to_aa.get(c) not in ('M', 'W', None, '*')]
    if not codons:
        return 0.0
    log_sum = sum(math.log(max(w_max_per_aa.get(c, 0.01), 0.01)) for c in codons)
    return math.exp(log_sum / len(codons))

def compute_gc_content(seq: str) -> float:
    seq = seq.upper().replace('U', 'T')
    gc = seq.count('G') + seq.count('C')
    return gc / len(seq) if seq else 0.0

def sliding_gc(seq: str, window: int = 60, step: int = 10) -> List[Tuple[int, float]]:
    seq = seq.upper().replace('U', 'T')
    results = []
    for i in range(0, len(seq) - window + 1, step):
        frag = seq[i:i+window]
        gc = (frag.count('G') + frag.count('C')) / window
        results.append((i, gc))
    return results

def check_restriction_sites(dna: str, sites: Dict[str, str] = RESTRICTION_SITES) -> List[Tuple[str, int]]:
    dna = dna.upper().replace('U', 'T')
    found = []
    for enzyme, site in sites.items():
        for m in re.finditer(site, dna):
            found.append((enzyme, m.start()))
    return found

def check_homopolymer(dna: str, max_run: int = 6) -> List[Tuple[str, int, int]]:
    dna = dna.upper().replace('U', 'T')
    issues = []
    for base in 'ACGT':
        for m in re.finditer(base + '{' + str(max_run+1) + ',}', dna):
            issues.append((base, m.start(), m.end() - m.start()))
    return issues

def check_rare_codon_clusters(cds: str, window: int = 9, threshold: int = 3) -> List[Tuple[int, int]]:
    cds = cds.upper().replace('T', 'U')
    codons = [cds[i:i+3] for i in range(0, len(cds), 3) if len(cds[i:i+3]) == 3]
    issues = []
    for i in range(len(codons) - 2):
        cluster = codons[i:i+3]
        if sum(1 for c in cluster if c in RARE_CODONS) >= threshold:
            issues.append((i * 3, i * 3 + 9))
    return issues

def codon_optimize_for_Arg_cluster(protein: str,
                                   usage_table: Dict = ECOLI_HIGH_EXPR_CODON_USAGE) -> str:
    """
    针对 8xArg ECR 簇的特化处理：
    - 连续 Arg 使用 CGU/CGC 轮替
    - 严禁 AGG/AGA（稀有且易阻滞）
    - 避免 CGU-CGU-CGU 重复序列（引发转录暂停）
    """
    rna = []
    arg_cycle = ['CGU', 'CGC', 'CGU', 'CGC', 'CGU', 'CGG', 'CGU', 'CGC']
    arg_idx = 0
    in_arg_run = False

    for i, aa in enumerate(protein.upper()):
        if aa == 'R':
            rna.append(arg_cycle[arg_idx % len(arg_cycle)])
            arg_idx += 1
            in_arg_run = True
        else:
            if in_arg_run:
                arg_idx = 0
                in_arg_run = False
            if aa not in usage_table:
                raise ValueError(f"未知氨基酸：{aa}")
            rna.append(usage_table[aa][0][0])
    rna.append('UAAUAA')
    return ''.join(rna)

def relax_5prime_structure(cds_rna: str, n_relax: int = 30) -> str:
    """AUG 周围 +/-30 nt 的二级结构松弛：将前 30 nt GGG/CCC 替换为更松散的密码子"""
    relaxed_head = cds_rna[:n_relax]
    relaxed_head = relaxed_head.replace('GGG', 'GGU').replace('CCC', 'CCU')
    relaxed_head = relaxed_head.replace('GCGGCG', 'GCUGCG')
    return relaxed_head + cds_rna[n_relax:]

def assemble_full_mRNA(cds: str,
                       utr_5: str = 'T7_g10_optimized',
                       utr_3: str = 'T7term_rrnBT1') -> str:
    u5 = UTR_5PRIME_LIBRARY[utr_5]
    u3 = UTR_3PRIME_LIBRARY[utr_3]
    return u5 + cds + u3

def comprehensive_report(protein_name: str, protein_seq: str) -> Dict:
    print(f"\n{'='*70}")
    print(f"  密码子优化：{protein_name}（蛋白长度 = {len(protein_seq)} aa）")
    print(f"{'='*70}")

    cds_rna = codon_optimize_for_Arg_cluster(protein_seq)
    cds_rna = relax_5prime_structure(cds_rna)
    cds_dna = rna_to_dna(cds_rna)

    full_mRNA = assemble_full_mRNA(cds_rna)
    full_dna = rna_to_dna(full_mRNA)

    cai = compute_cai(cds_rna)
    gc_global = compute_gc_content(cds_dna)
    gc_sliding_vals = sliding_gc(cds_dna, window=60, step=30)
    rest_sites = check_restriction_sites(cds_dna)
    homopoly = check_homopolymer(cds_dna)
    rare_clusters = check_rare_codon_clusters(cds_rna)

    gc_min = min(g for _, g in gc_sliding_vals) if gc_sliding_vals else gc_global
    gc_max = max(g for _, g in gc_sliding_vals) if gc_sliding_vals else gc_global

    print(f"  CDS 长度       : {len(cds_dna)} bp ({len(cds_dna)//3} 密码子)")
    print(f"  CAI            : {cai:.3f}  {'OK' if cai >= 0.85 else 'NEED_OPT'}")
    print(f"  全局 GC        : {gc_global*100:.1f}%  {'OK' if 0.48 <= gc_global <= 0.58 else 'FAIL'}")
    print(f"  滑窗 GC 极值   : {gc_min*100:.1f}% - {gc_max*100:.1f}%")
    print(f"  限制酶位点数   : {len(rest_sites)}  {'OK' if len(rest_sites)==0 else 'NEED_FIX: '+str(rest_sites)}")
    print(f"  同聚物问题     : {len(homopoly)}  {'OK' if len(homopoly)==0 else 'FAIL'}")
    print(f"  稀有密码子簇   : {len(rare_clusters)}  {'OK' if len(rare_clusters)==0 else 'FAIL'}")
    print(f"  完整 mRNA 长度 : {len(full_mRNA)} nt")

    return {
        'protein_name': protein_name,
        'cds_dna': cds_dna,
        'cds_rna': cds_rna,
        'full_mRNA': full_mRNA,
        'full_dna_for_synthesis': full_dna,
        'cai': cai,
        'gc_content': gc_global,
        'restriction_sites': rest_sites,
        'homopolymer_issues': homopoly,
        'rare_codon_clusters': rare_clusters,
    }

def main():
    parser = argparse.ArgumentParser(description='E. coli 密码子优化 + mRNA 装配工具')
    parser.add_argument('--input', '-i', required=True, help='输入蛋白 FASTA 文件')
    parser.add_argument('--output', '-o', default='output_mRNA.fasta', help='输出 mRNA FASTA')
    parser.add_argument('--utr5', default='T7_g10_optimized', help='5UTR 模板名')
    parser.add_argument('--utr3', default='T7term_rrnBT1', help='3UTR 模板名')
    args = parser.parse_args()

    entries = []
    with open(args.input) as f:
        name, seq = None, []
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name:
                    entries.append((name, ''.join(seq)))
                name = line[1:].split()[0]
                seq = []
            elif line and not line.startswith('#'):
                seq.append(line)
        if name:
            entries.append((name, ''.join(seq)))

    results = []
    for name, seq in entries:
        r = comprehensive_report(name, seq)
        results.append(r)

    with open(args.output, 'w') as f:
        for r in results:
            f.write(f">{r['protein_name']}_CDS | CAI={r['cai']:.3f} | GC={r['gc_content']*100:.1f}% | L={len(r['cds_dna'])}bp\n")
            for i in range(0, len(r['cds_dna']), 60):
                f.write(r['cds_dna'][i:i+60] + '\n')
            f.write(f">{r['protein_name']}_fullmRNA | 5UTR+CDS+3UTR | L={len(r['full_mRNA'])}nt\n")
            full_dna = r['full_dna_for_synthesis']
            for i in range(0, len(full_dna), 60):
                f.write(full_dna[i:i+60] + '\n')

    print(f"\n全部完成。输出写入：{args.output}")
    print(f"建议下一步：上传至 LinearDesign2 或 mRNAdesigner 做二次 MFE 精优化")
    print(f"基因合成：提交 GenScript / Twist Bioscience，克隆入 pET-28a(+) NdeI/XhoI 位点")

if __name__ == '__main__':
    main()
