#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LinearDesign2 / mRNAdesigner 二次优化入口
==========================================

本脚本调用 LinearDesign 的联合 CAI + MFE 优化，对上游脚本输出的 CDS 做精细化处理。

依赖安装：
    git clone https://github.com/LinearDesignSoftware/LinearDesign.git
    cd LinearDesign && make

使用方法：
    python3 rerun_lineardesign.py -i top5_designs.fasta -o top5_lineardesign_out.fasta --lam 5

目标函数：
    L(x) = MFE(x) - lambda * |p| * log(CAI(x))

lambda 取值策略（LinearDesign 论文 2023）：
  lambda = 0    纯 MFE 最稳定（CAI ~ 0.55）
  lambda = 1    平衡          （CAI ~ 0.65）
  lambda = 3    倾向 CAI       （CAI ~ 0.75）
  lambda = 5    强 CAI 偏置   （CAI ~ 0.85）  ← 推荐（E. coli 高表达）
  lambda = 100  纯 CAI 优化   （CAI ~ 1.00）
"""

import argparse
import subprocess
import shutil
import json


def check_dependencies():
    missing = []
    for tool in ['lineardesign', 'RNAfold', 'dnachisel']:
        if shutil.which(tool) is None:
            missing.append(tool)
    if missing:
        print(f"以下依赖缺失：{missing}")
        print("   安装指南：")
        print("   - LinearDesign: git clone https://github.com/LinearDesignSoftware/LinearDesign.git && make")
        print("   - ViennaRNA:   conda install -c bioconda viennarna")
        print("   - DNAchisel:   pip install dnachisel biopython")
    return len(missing) == 0


def run_lineardesign(protein_seq: str, lambda_param: float = 5.0,
                     codon_usage: str = 'ecoli'):
    """调用 LinearDesign 外部工具"""
    cmd = ['lineardesign', '--lambda', str(lambda_param), '--codonusage', codon_usage]
    result = subprocess.run(cmd, input=protein_seq, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"LinearDesign 失败：{result.stderr}")

    lines = [l for l in result.stdout.strip().split('\n') if l.strip()]
    mRNA = lines[0]
    structure = lines[1] if len(lines) > 1 else ''
    try:
        mfe = float(lines[2].split()[-1].strip('()'))
    except (ValueError, IndexError):
        mfe = 0.0

    return {'mRNA': mRNA, 'structure': structure, 'mfe': mfe}


def run_mrna_designer_web(protein_seq: str):
    """生成 mRNAdesigner Web 服务器的参数模板"""
    return {
        'cds_sequence': protein_seq,
        'target_species': 'Escherichia_coli',
        'gc_content_min': 0.48,
        'gc_content_max': 0.58,
        'max_stem_length': 10,
        'rare_codon_threshold': 0.10,
        'search_iterations': 1000,
        'avoid_motifs': ['AAUAAA', 'GAAUUC', 'CAUAUG', 'CUCGAG',
                         'GGGGG', 'CCCCC', 'AAAAA', 'UUUUU'],
        'utr5_library': 'T7_g10_optimized',
        'utr3_library': 'T7term_rrnBT1',
    }


def run_dnachisel_constraint_solver(dna_seq: str):
    """DNAchisel 约束求解：避开限制酶位点、保持 CAI、避免同聚物"""
    try:
        from dnachisel import (DnaOptimizationProblem, EnforceGCContent,
                               AvoidPattern, EnforceTranslation,
                               CodonOptimize, AvoidHairpins)
        problem = DnaOptimizationProblem(
            sequence=dna_seq,
            constraints=[
                EnforceTranslation(),
                AvoidPattern('GAATTC'),   # EcoRI
                AvoidPattern('CATATG'),   # NdeI
                AvoidPattern('CTCGAG'),   # XhoI
                AvoidPattern('GGATCC'),   # BamHI
                AvoidPattern('AAGCTT'),   # HindIII
                AvoidPattern('AGATCT'),   # BglII
                EnforceGCContent(mini=0.48, maxi=0.58, window=60),
                AvoidHairpins(stem_size=10, hairpin_window=60),
            ],
            objectives=[CodonOptimize(species='e_coli')]
        )
        problem.resolve_constraints()
        problem.optimize()
        return problem.sequence
    except ImportError:
        print("DNAchisel 未安装，跳过约束求解步骤")
        return dna_seq


def main():
    parser = argparse.ArgumentParser(description='LinearDesign + DNAchisel 二次优化')
    parser.add_argument('--input', '-i', required=True, help='输入蛋白 FASTA')
    parser.add_argument('--output', '-o', default='lineardesign_optimized.fasta')
    parser.add_argument('--lam', dest='lam', type=float, default=5.0,
                        help='CAI-MFE 权衡参数（0 = 纯 MFE；无穷 = 纯 CAI；推荐 5.0）')
    parser.add_argument('--skip-dnachisel', action='store_true', help='跳过 DNAchisel 约束求解')
    args = parser.parse_args()

    print("=" * 70)
    print("LinearDesign2 + mRNAdesigner + DNAchisel 联合优化")
    print("=" * 70)

    check_dependencies()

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

    with open(args.output, 'w') as fout:
        for name, seq in entries:
            print(f"\n>>> 优化：{name}（L={len(seq)} aa）")
            try:
                ld_result = run_lineardesign(seq, lambda_param=args.lam)
                mRNA = ld_result['mRNA']
                print(f"    LinearDesign MFE: {ld_result['mfe']:.2f} kcal/mol")

                dna = mRNA.replace('U', 'T')
                if not args.skip_dnachisel:
                    dna = run_dnachisel_constraint_solver(dna)

                fout.write(f">{name}_lineardesign | lambda={args.lam} | MFE={ld_result['mfe']:.2f}\n")
                for i in range(0, len(dna), 60):
                    fout.write(dna[i:i+60] + '\n')

            except RuntimeError as e:
                print(f"    优化失败：{e}")
                params = run_mrna_designer_web(seq)
                with open(f"mrna_designer_params_{name}.json", 'w') as pf:
                    json.dump(params, pf, indent=2)
                print(f"    已生成 mRNAdesigner 参数模板")

    print(f"\n全部完成。输出：{args.output}")


if __name__ == '__main__':
    main()
