"""
Step 04: Structure validation screening using RF3 (RosettaFold3)
Batch predict structures for designed sequences → filter by quality metrics.

Uses `rf3 fold` CLI from Foundry.

Usage:
  python 04_run_af2_screen.py --input-dir data/results/ab42_binder/sequences --output-dir data/results/ab42_binder/rf3_screen
"""

import argparse
import json
import subprocess
import os
from pathlib import Path
from dataclasses import dataclass, asdict


PROJECT_ROOT = Path(__file__).parent.parent


@dataclass
class ScreenResult:
    name: str
    plddt_mean: float
    plddt_min: float
    ptm: float
    pae_mean: float
    passed: bool


THRESHOLDS = {
    "plddt_mean_min": 85.0,
    "plddt_min_min": 60.0,
    "ptm_min": 0.7,
    "pae_mean_max": 5.0,
}


def run_rf3_screen(input_dir: Path, output_dir: Path):
    """Run RF3 structure predictions on designed sequences."""
    output_dir.mkdir(parents=True, exist_ok=True)

    # Collect all CIF/PDB files from MPNN output (or FASTA files)
    inputs = sorted(
        list(input_dir.glob("**/*.pdb"))
        + list(input_dir.glob("**/*.cif"))
        + list(input_dir.glob("**/*.fa"))
        + list(input_dir.glob("**/*.fasta"))
    )

    print(f"\n{'='*60}")
    print(f"RF3 Structure Validation Screen")
    print(f"Input files: {len(inputs)}")
    print(f"Thresholds: pLDDT>{THRESHOLDS['plddt_mean_min']}, "
          f"pTM>{THRESHOLDS['ptm_min']}, PAE<{THRESHOLDS['pae_mean_max']}")
    print(f"Output: {output_dir}")
    print(f"{'='*60}\n")

    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(exist_ok=True)

    results = []
    for i, inp in enumerate(inputs):
        out_subdir = output_dir / inp.stem
        out_subdir.mkdir(exist_ok=True)

        # RF3 fold command
        cmd = [
            "rf3", "fold",
            f"inputs={os.path.abspath(inp)}",
            f"out_dir={out_subdir}",
        ]

        result = subprocess.run(cmd, capture_output=True, text=True)

        if result.returncode == 0:
            metrics = parse_metrics(out_subdir)
            if metrics:
                passed = (
                    metrics["plddt_mean"] >= THRESHOLDS["plddt_mean_min"]
                    and metrics["ptm"] >= THRESHOLDS["ptm_min"]
                    and metrics["pae_mean"] <= THRESHOLDS["pae_mean_max"]
                )
                r = ScreenResult(
                    name=inp.stem,
                    plddt_mean=metrics["plddt_mean"],
                    plddt_min=metrics["plddt_min"],
                    ptm=metrics["ptm"],
                    pae_mean=metrics["pae_mean"],
                    passed=passed,
                )
                results.append(r)

                status = "✓ PASS" if passed else "✗ FAIL"
                if (i + 1) % 100 == 0 or passed:
                    print(f"  [{i+1}/{len(inputs)}] {inp.stem}: "
                          f"pLDDT={r.plddt_mean:.1f} pTM={r.ptm:.2f} "
                          f"PAE={r.pae_mean:.1f} → {status}")

    # Summary
    passed = [r for r in results if r.passed]
    print(f"\n{'='*60}")
    print(f"RF3 Screening Summary")
    print(f"  Total predicted: {len(results)}")
    print(f"  Passed: {len(passed)} ({100*len(passed)/max(len(results),1):.1f}%)")
    print(f"  Failed: {len(results) - len(passed)}")
    print(f"{'='*60}")

    results_file = output_dir / "rf3_screening_results.json"
    with open(results_file, "w") as f:
        json.dump([asdict(r) for r in results], f, indent=2)

    passed_file = output_dir / "passed_designs.txt"
    with open(passed_file, "w") as f:
        for r in sorted(passed, key=lambda x: x.plddt_mean, reverse=True):
            f.write(f"{r.name}\t{r.plddt_mean:.1f}\t{r.ptm:.2f}\t{r.pae_mean:.1f}\n")

    print(f"Results: {results_file}")
    print(f"Passed: {passed_file}")
    return results


def parse_metrics(result_dir: Path) -> dict:
    """Parse RF3 output metrics from JSON files."""
    for fname in ["metrics.json", "scores.json", "prediction_metrics.json"]:
        mf = result_dir / fname
        if mf.exists():
            with open(mf) as f:
                data = json.load(f)
                return {
                    "plddt_mean": data.get("plddt", data.get("plddt_mean", 0)),
                    "plddt_min": data.get("plddt_min", 0),
                    "ptm": data.get("ptm", 0),
                    "pae_mean": data.get("pae", data.get("pae_mean", 99)),
                }
    # Try to find any JSON in the dir
    jsons = list(result_dir.glob("*.json"))
    if jsons:
        with open(jsons[0]) as f:
            data = json.load(f)
            if isinstance(data, dict):
                return {
                    "plddt_mean": data.get("plddt", 0),
                    "plddt_min": data.get("plddt_min", 0),
                    "ptm": data.get("ptm", 0),
                    "pae_mean": data.get("pae", 99),
                }
    return None


def main():
    parser = argparse.ArgumentParser(description="RF3 structure validation screening")
    parser.add_argument("--input-dir", type=Path, required=True,
                       help="Directory with MPNN output (PDBs/CIFs/FASTAs)")
    parser.add_argument("--output-dir", type=Path, required=True,
                       help="Output directory for RF3 predictions")
    args = parser.parse_args()

    run_rf3_screen(args.input_dir, args.output_dir)


if __name__ == "__main__":
    main()
