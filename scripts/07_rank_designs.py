"""
Step 07: Rank designs by composite score and select TOP-N for CRO synthesis
Combines: AF2 quality + Binding energy + Solubility + Conformational metrics
"""

import argparse
import json
from pathlib import Path
from dataclasses import dataclass, field


@dataclass
class DesignScore:
    name: str
    plddt_mean: float = 0.0
    ptm: float = 0.0
    pae_mean: float = 99.0
    ddg: float = 0.0          # Rosetta binding ΔΔG (kcal/mol, more negative = better)
    solubility: float = 0.0   # CamSol score
    composite: float = 0.0    # Final ranking score


def compute_composite(s: DesignScore, weights: dict) -> float:
    """Weighted composite score. Higher = better."""
    score = (
        weights["plddt"] * (s.plddt_mean / 100.0)
        + weights["ptm"] * s.ptm
        + weights["pae"] * max(0, 1.0 - s.pae_mean / 20.0)
        + weights["ddg"] * min(1.0, max(0, -s.ddg / 30.0))
        + weights["solubility"] * max(0, min(1.0, s.solubility / 5.0))
    )
    return score


DEFAULT_WEIGHTS = {
    "plddt": 0.25,
    "ptm": 0.20,
    "pae": 0.15,
    "ddg": 0.25,
    "solubility": 0.15,
}


def rank_designs(results_dir: Path, top_n: int = 20):
    """Load all scoring data and produce final ranking."""

    # Load AF2 results
    af2_file = results_dir / "af2_screening_results.json"
    if not af2_file.exists():
        print(f"No AF2 results found at {af2_file}")
        return []

    with open(af2_file) as f:
        af2_data = {d["name"]: d for d in json.load(f) if d.get("passed", False)}

    print(f"Loaded {len(af2_data)} AF2-passing designs")

    # Load Rosetta DDG if available
    ddg_file = results_dir / "rosetta_ddg_results.json"
    ddg_data = {}
    if ddg_file.exists():
        with open(ddg_file) as f:
            ddg_data = {d["name"]: d["ddg"] for d in json.load(f)}

    # Load solubility if available
    sol_file = results_dir / "camsol_results.json"
    sol_data = {}
    if sol_file.exists():
        with open(sol_file) as f:
            sol_data = {d["name"]: d["score"] for d in json.load(f)}

    # Combine scores
    designs = []
    for name, af2 in af2_data.items():
        s = DesignScore(
            name=name,
            plddt_mean=af2.get("plddt_mean", 0),
            ptm=af2.get("ptm", 0),
            pae_mean=af2.get("pae_mean", 99),
            ddg=ddg_data.get(name, 0),
            solubility=sol_data.get(name, 2.5),
        )
        s.composite = compute_composite(s, DEFAULT_WEIGHTS)
        designs.append(s)

    # Sort by composite score
    designs.sort(key=lambda x: x.composite, reverse=True)

    # Print ranking
    print(f"\n{'='*80}")
    print(f"{'Rank':<5} {'Name':<30} {'pLDDT':>6} {'pTM':>5} {'PAE':>5} "
          f"{'ΔΔG':>6} {'Sol':>5} {'Score':>7}")
    print(f"{'='*80}")

    for i, d in enumerate(designs[:top_n]):
        marker = " ★" if i < 5 else ""
        print(f"{i+1:<5} {d.name:<30} {d.plddt_mean:>6.1f} {d.ptm:>5.2f} "
              f"{d.pae_mean:>5.1f} {d.ddg:>6.1f} {d.solubility:>5.1f} "
              f"{d.composite:>7.3f}{marker}")

    print(f"\n{'='*80}")
    print(f"TOP {top_n} selected for CRO synthesis")

    # Save ranking
    ranking_file = results_dir / "final_ranking.json"
    with open(ranking_file, "w") as f:
        json.dump([vars(d) for d in designs[:top_n]], f, indent=2)

    # Generate CRO order summary
    cro_file = results_dir / "cro_order_summary.txt"
    with open(cro_file, "w") as f:
        f.write("# CRO Protein Synthesis Order\n")
        f.write(f"# Date: auto-generated\n")
        f.write(f"# Total designs: {top_n}\n")
        f.write(f"# Expression system: E. coli BL21(DE3)\n")
        f.write(f"# Purification: Ni-NTA + SEC\n\n")
        for i, d in enumerate(designs[:top_n]):
            f.write(f"Design_{i+1}: {d.name}\n")
            f.write(f"  Composite Score: {d.composite:.3f}\n")
            f.write(f"  pLDDT: {d.plddt_mean:.1f}, pTM: {d.ptm:.2f}\n\n")

    print(f"Ranking saved to {ranking_file}")
    print(f"CRO order: {cro_file}")

    return designs[:top_n]


def main():
    parser = argparse.ArgumentParser(description="Rank designs and select for CRO")
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--top-n", type=int, default=20)
    args = parser.parse_args()

    rank_designs(args.results_dir, args.top_n)


if __name__ == "__main__":
    main()
