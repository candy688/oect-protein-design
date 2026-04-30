#!/usr/bin/env python3
"""Codon-optimize protein sequences for E. coli expression.

Reads designed protein sequences (FASTA) and outputs codon-optimized DNA
sequences ready for gene synthesis (CRO order). Uses DNAchisel or a built-in
codon table when DNAchisel is unavailable.
"""

import argparse
import json
import random
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent

# E. coli K12 high-expression codon table (frequency-weighted)
ECOLI_CODON_TABLE = {
    "A": ["GCG", "GCC", "GCA", "GCT"],
    "R": ["CGC", "CGT", "CGG", "CGA", "AGG", "AGA"],
    "N": ["AAC", "AAT"],
    "D": ["GAT", "GAC"],
    "C": ["TGC", "TGT"],
    "E": ["GAA", "GAG"],
    "Q": ["CAG", "CAA"],
    "G": ["GGC", "GGT", "GGA", "GGG"],
    "H": ["CAC", "CAT"],
    "I": ["ATT", "ATC", "ATA"],
    "L": ["CTG", "CTT", "CTC", "CTT", "TTA", "TTG"],
    "K": ["AAA", "AAG"],
    "M": ["ATG"],
    "F": ["TTC", "TTT"],
    "P": ["CCG", "CCA", "CCT", "CCC"],
    "S": ["AGC", "TCG", "TCC", "TCT", "TCA", "AGT"],
    "T": ["ACC", "ACG", "ACT", "ACA"],
    "W": ["TGG"],
    "Y": ["TAC", "TAT"],
    "V": ["GTG", "GTT", "GTC", "GTA"],
    "*": ["TAA", "TGA", "TAG"],
}

# E. coli preferred codons (highest usage frequency)
ECOLI_PREFERRED = {
    "A": "GCG", "R": "CGC", "N": "AAC", "D": "GAT", "C": "TGC",
    "E": "GAA", "Q": "CAG", "G": "GGC", "H": "CAC", "I": "ATT",
    "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCG",
    "S": "AGC", "T": "ACC", "W": "TGG", "Y": "TAC", "V": "GTG",
    "*": "TAA",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Codon-optimize protein sequences for E. coli expression"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory with FASTA protein sequences (from ranking)"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for DNA sequences"
    )
    parser.add_argument(
        "--organism", default="e_coli",
        help="Target organism (default: e_coli)"
    )
    parser.add_argument(
        "--add-his-tag", action="store_true", default=True,
        help="Add C-terminal 6xHis tag (default: True)"
    )
    parser.add_argument(
        "--add-stop", action="store_true", default=True,
        help="Add stop codon (default: True)"
    )
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def read_fasta(fasta_path: Path) -> list[tuple[str, str]]:
    """Read FASTA file, return list of (header, sequence) tuples."""
    entries = []
    header = ""
    seq_lines = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    entries.append((header, "".join(seq_lines)))
                header = line[1:]
                seq_lines = []
            else:
                seq_lines.append(line)
    if header:
        entries.append((header, "".join(seq_lines)))
    return entries


def codon_optimize_simple(protein_seq: str, seed: int = 42) -> str:
    """Simple codon optimization using E. coli preferred codons with ~20% wobble."""
    rng = random.Random(seed)
    codons = []
    for aa in protein_seq.upper():
        if aa in ECOLI_PREFERRED:
            if rng.random() < 0.8:
                codons.append(ECOLI_PREFERRED[aa])
            else:
                codons.append(rng.choice(ECOLI_CODON_TABLE[aa]))
        else:
            raise ValueError(f"Unknown amino acid: {aa}")
    return "".join(codons)


def try_dnachisel_optimize(protein_seq: str) -> str | None:
    """Try using DNAchisel for advanced codon optimization."""
    try:
        from dnachisel import (DnaOptimizationProblem, CodonOptimize,
                               AvoidPattern, EnforceGCContent)

        naive_dna = codon_optimize_simple(protein_seq)

        problem = DnaOptimizationProblem(
            sequence=naive_dna,
            objectives=[CodonOptimize(species="e_coli")],
            constraints=[
                AvoidPattern("GAATTC"),  # EcoRI
                AvoidPattern("GGATCC"),  # BamHI
                AvoidPattern("AAGCTT"),  # HindIII
                EnforceGCContent(mini=0.35, maxi=0.65, window=50),
            ],
        )
        problem.resolve_constraints()
        problem.optimize()
        return problem.sequence
    except ImportError:
        return None


def compute_gc_content(dna_seq: str) -> float:
    """Compute GC content as fraction."""
    gc = sum(1 for nt in dna_seq.upper() if nt in "GC")
    return gc / len(dna_seq) if dna_seq else 0.0


def check_restriction_sites(dna_seq: str) -> list[str]:
    """Check for common restriction enzyme sites."""
    sites = {
        "EcoRI": "GAATTC", "BamHI": "GGATCC", "HindIII": "AAGCTT",
        "NdeI": "CATATG", "XhoI": "CTCGAG", "NcoI": "CCATGG",
    }
    found = []
    for name, site in sites.items():
        if site in dna_seq.upper():
            found.append(name)
    return found


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    random.seed(args.seed)

    # Find all FASTA files
    fasta_files = sorted(input_dir.rglob("*.fa")) + sorted(input_dir.rglob("*.fasta"))
    if not fasta_files:
        print(f"ERROR: No FASTA files found in {input_dir}")
        sys.exit(1)

    print(f"Codon Optimization for E. coli Expression")
    print(f"  Input FASTAs: {len(fasta_files)}")
    print(f"  His-tag: {'C-terminal 6xHis' if args.add_his_tag else 'None'}")
    print()

    all_entries = []
    order_lines = ["Gene_Name\tProtein_Length\tDNA_Length\tGC%\tRestriction_Sites"]

    for fasta_path in fasta_files:
        entries = read_fasta(fasta_path)
        for header, protein_seq in entries:
            name = header.split(",")[0].split()[0]

            # Add His-tag
            if args.add_his_tag:
                protein_seq += "HHHHHH"

            # Codon optimization
            dna_seq = try_dnachisel_optimize(protein_seq)
            method = "DNAchisel"
            if dna_seq is None:
                dna_seq = codon_optimize_simple(protein_seq, args.seed)
                method = "preferred_codons"

            # Add stop codon
            if args.add_stop:
                dna_seq += "TAA"

            # QC metrics
            gc = compute_gc_content(dna_seq)
            sites = check_restriction_sites(dna_seq)

            print(f"  {name}: {len(protein_seq)}aa → {len(dna_seq)}bp  "
                  f"GC={gc:.1%}  RE_sites={sites or 'none'}  [{method}]")

            all_entries.append((name, protein_seq, dna_seq, gc, sites))
            order_lines.append(
                f"{name}\t{len(protein_seq)}\t{len(dna_seq)}\t{gc:.3f}\t"
                f"{','.join(sites) if sites else 'none'}"
            )

    # Save DNA FASTA
    dna_fasta = output_dir / "codon_optimized.fasta"
    with open(dna_fasta, "w") as f:
        for name, prot, dna, gc, _ in all_entries:
            f.write(f">{name} | {len(prot)}aa | GC={gc:.1%} | E.coli_optimized\n")
            # Wrap at 80 characters
            for i in range(0, len(dna), 80):
                f.write(dna[i:i+80] + "\n")

    # Save protein FASTA (with His-tag)
    prot_fasta = output_dir / "proteins_with_tag.fasta"
    with open(prot_fasta, "w") as f:
        for name, prot, _, _, _ in all_entries:
            f.write(f">{name}\n{prot}\n")

    # Save CRO order summary
    order_file = output_dir / "cro_gene_synthesis_order.tsv"
    order_file.write_text("\n".join(order_lines) + "\n")

    # Save metadata JSON
    meta = {
        name: {
            "protein_length": len(prot),
            "dna_length": len(dna),
            "gc_content": gc,
            "restriction_sites": sites,
            "his_tag": args.add_his_tag,
            "organism": args.organism,
        }
        for name, prot, dna, gc, sites in all_entries
    }
    meta_file = output_dir / "codon_optimization_results.json"
    meta_file.write_text(json.dumps(meta, indent=2))

    print(f"\n{'='*50}")
    print(f"  Sequences: {len(all_entries)}")
    print(f"  DNA FASTA: {dna_fasta}")
    print(f"  CRO order: {order_file}")
    print(f"  Metadata:  {meta_file}")


if __name__ == "__main__":
    main()
