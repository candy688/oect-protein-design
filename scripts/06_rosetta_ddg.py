#!/usr/bin/env python3
"""Compute binding free energy (ΔΔG) using Rosetta interface energy analysis.

Wraps PyRosetta or the Rosetta `InterfaceAnalyzerMover` to score protein-ligand
or protein-protein binding interfaces. Outputs rosetta_ddg_results.json
consumed by 07_rank_designs.py.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent

# ΔΔG thresholds (kcal/mol, more negative = stronger binding)
THRESHOLDS = {
    "ddg_max": -5.0,   # Minimum binding energy to pass
    "sasa_min": 400.0,  # Minimum buried SASA (Å²) at interface
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compute Rosetta ΔΔG for designed protein-ligand complexes"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory with complex PDB files (from Boltz-2 holo predictions)"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for ΔΔG results"
    )
    parser.add_argument(
        "--partner-chains", default="A_B",
        help="Chain partner definition for interface (default: A_B)"
    )
    parser.add_argument(
        "--relax-rounds", type=int, default=3,
        help="FastRelax rounds before scoring (default: 3)"
    )
    return parser.parse_args()


def find_complex_pdbs(input_dir: Path) -> list[Path]:
    """Find all PDB files representing protein-ligand complexes."""
    return sorted(input_dir.rglob("*holo*.pdb"))


def run_pyrosetta_ddg(pdb_path: Path, output_dir: Path,
                      partner_chains: str, relax_rounds: int) -> dict | None:
    """Compute ΔΔG using PyRosetta InterfaceAnalyzerMover."""
    script = f"""
import pyrosetta
from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
from pyrosetta.rosetta.protocols.relax import FastRelax

pyrosetta.init("-mute all -ignore_unrecognized_res true")

pose = pyrosetta.pose_from_pdb("{pdb_path}")
scorefxn = pyrosetta.get_fa_scorefxn()

# FastRelax
relax = FastRelax()
relax.set_scorefxn(scorefxn)
relax.max_iter({relax_rounds})
relax.apply(pose)

# Interface analysis
iam = InterfaceAnalyzerMover("{partner_chains}")
iam.set_scorefunction(scorefxn)
iam.set_compute_interface_energy(True)
iam.set_compute_separated_sasa(True)
iam.apply(pose)

import json
result = {{
    "ddg": iam.get_interface_dG(),
    "dSASA": iam.get_interface_delta_sasa(),
    "packstat": iam.get_interface_packstat(),
    "total_score": scorefxn(pose),
}}
with open("{output_dir / pdb_path.stem}_ddg.json", "w") as f:
    json.dump(result, f)
print(json.dumps(result))
"""
    script_path = output_dir / f"{pdb_path.stem}_ddg_script.py"
    script_path.write_text(script)

    result = subprocess.run(
        [sys.executable, str(script_path)],
        capture_output=True, text=True, timeout=600
    )

    script_path.unlink(missing_ok=True)

    if result.returncode != 0:
        return None

    # Parse output
    for line in result.stdout.strip().split("\n"):
        try:
            return json.loads(line)
        except json.JSONDecodeError:
            continue

    # Try reading saved file
    ddg_file = output_dir / f"{pdb_path.stem}_ddg.json"
    if ddg_file.exists():
        return json.loads(ddg_file.read_text())

    return None


def run_rosetta_cli_ddg(pdb_path: Path, output_dir: Path,
                        partner_chains: str) -> dict | None:
    """Fallback: use Rosetta CLI InterfaceAnalyzer if PyRosetta unavailable."""
    cmd = [
        "InterfaceAnalyzer",
        "-s", str(pdb_path),
        "-interface", partner_chains,
        "-compute_packstat", "true",
        "-out:file:score_only", str(output_dir / f"{pdb_path.stem}_ddg.sc"),
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

    if result.returncode != 0:
        return None

    # Parse scorefile
    sc_file = output_dir / f"{pdb_path.stem}_ddg.sc"
    if sc_file.exists():
        lines = sc_file.read_text().strip().split("\n")
        if len(lines) >= 2:
            headers = lines[0].split()
            values = lines[1].split()
            data = dict(zip(headers, values))
            return {
                "ddg": float(data.get("dG_separated", 0)),
                "dSASA": float(data.get("dSASA_int", 0)),
            }
    return None


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Find holo complex PDBs
    pdbs = find_complex_pdbs(input_dir)

    # Fallback: find all PDBs if no holo-specific ones
    if not pdbs:
        pdbs = sorted(input_dir.rglob("*.pdb"))

    if not pdbs:
        print(f"ERROR: No PDB files found in {input_dir}")
        sys.exit(1)

    print(f"Rosetta ΔΔG Calculation")
    print(f"  Input PDBs: {len(pdbs)}")
    print(f"  Partner chains: {args.partner_chains}")
    print(f"  Relax rounds: {args.relax_rounds}")
    print()

    results = {}
    passed = 0

    for i, pdb in enumerate(pdbs, 1):
        name = pdb.stem
        print(f"  [{i}/{len(pdbs)}] {name} ... ", end="", flush=True)

        # Try PyRosetta first, then CLI fallback
        metrics = run_pyrosetta_ddg(
            pdb, output_dir, args.partner_chains, args.relax_rounds
        )
        if metrics is None:
            metrics = run_rosetta_cli_ddg(pdb, output_dir, args.partner_chains)

        if metrics is None:
            print("FAILED")
            results[name] = {"ddg": 0.0, "error": "computation_failed"}
            continue

        ddg = metrics.get("ddg", 0.0)
        sasa = metrics.get("dSASA", 0.0)
        is_pass = ddg <= THRESHOLDS["ddg_max"] and sasa >= THRESHOLDS["sasa_min"]

        if is_pass:
            passed += 1

        status = "PASS" if is_pass else "WEAK"
        print(f"ΔΔG={ddg:.1f} kcal/mol  SASA={sasa:.0f} Å²  [{status}]")

        results[name] = {
            "ddg": ddg,
            "dSASA": sasa,
            "packstat": metrics.get("packstat"),
            "passed": is_pass,
        }

    # Save results in format consumed by 07_rank_designs.py
    results_file = output_dir / "rosetta_ddg_results.json"
    results_file.write_text(json.dumps(results, indent=2))

    print(f"\n{'='*50}")
    print(f"  Passed: {passed}/{len(pdbs)} (ΔΔG ≤ {THRESHOLDS['ddg_max']})")
    print(f"  Results: {results_file}")


if __name__ == "__main__":
    main()
