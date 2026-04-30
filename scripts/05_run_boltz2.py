#!/usr/bin/env python3
"""Run Boltz-2 for dual-state (apo/holo) structure + binding affinity prediction.

Wraps the `boltz` CLI to predict both apo and holo conformations of designed
proteins, and estimates binding free energy (ΔG) for the protein-ligand complex.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run Boltz-2 apo/holo dual-state prediction"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory containing designed protein PDBs/CIFs from RF3 screening"
    )
    parser.add_argument(
        "--ligand-pdb",
        help="Path to ligand PDB file (e.g., data/ligands/gaba.pdb)"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for Boltz-2 predictions"
    )
    parser.add_argument(
        "--mode", choices=["apo", "holo", "both"], default="both",
        help="Prediction mode: apo-only, holo-only, or both (default: both)"
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--device", default="mps",
                        help="Compute device: mps, cuda, cpu")
    return parser.parse_args()


def find_input_files(input_dir: Path) -> list[Path]:
    """Find all structure files (PDB/CIF/FASTA) in input directory."""
    patterns = ["*.pdb", "*.cif", "*.fa", "*.fasta"]
    files = []
    for pat in patterns:
        files.extend(input_dir.rglob(pat))
    return sorted(set(files))


def write_boltz_yaml(protein_path: Path, ligand_path: Path | None,
                     output_path: Path, mode: str) -> Path:
    """Write a Boltz-2 input YAML for a single prediction job."""
    yaml_path = output_path / f"{protein_path.stem}_{mode}.yaml"

    lines = [
        "version: 1",
        "sequences:",
        f"  - protein:",
        f"      id: A",
    ]

    # Check if input is FASTA or structure
    suffix = protein_path.suffix.lower()
    if suffix in (".fa", ".fasta"):
        # Read sequence from FASTA
        seq = ""
        with open(protein_path) as f:
            for line in f:
                if not line.startswith(">"):
                    seq += line.strip()
        lines.append(f"      sequence: \"{seq}\"")
    else:
        lines.append(f"      pdb: \"{protein_path}\"")

    if mode == "holo" and ligand_path is not None:
        lines.extend([
            f"  - ligand:",
            f"      id: B",
            f"      sdf: \"{ligand_path.with_suffix('.sdf')}\"",
        ])

    yaml_path.parent.mkdir(parents=True, exist_ok=True)
    yaml_path.write_text("\n".join(lines) + "\n")
    return yaml_path


def run_boltz_predict(yaml_path: Path, output_dir: Path,
                      device: str, seed: int) -> dict | None:
    """Run boltz predict and parse output metrics."""
    cmd = [
        "boltz", "predict",
        str(yaml_path),
        "--out_dir", str(output_dir),
        "--accelerator", "gpu" if device in ("cuda", "mps") else "cpu",
        "--seed", str(seed),
    ]

    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=600
    )

    if result.returncode != 0:
        return None

    # Parse output metrics
    metrics = {}
    out_subdir = output_dir / yaml_path.stem
    for json_file in out_subdir.rglob("*.json"):
        try:
            data = json.loads(json_file.read_text())
            if isinstance(data, dict):
                metrics.update(data)
        except (json.JSONDecodeError, OSError):
            continue

    return metrics if metrics else {"status": "completed", "output_dir": str(out_subdir)}


def extract_affinity(holo_metrics: dict) -> float | None:
    """Extract binding affinity (ΔG) from Boltz-2 holo prediction."""
    for key in ("binding_affinity", "delta_g", "affinity", "dG"):
        if key in holo_metrics:
            return float(holo_metrics[key])
    return None


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    ligand_path = Path(args.ligand_pdb) if args.ligand_pdb else None
    output_dir.mkdir(parents=True, exist_ok=True)

    input_files = find_input_files(input_dir)
    if not input_files:
        print(f"ERROR: No input files found in {input_dir}")
        sys.exit(1)

    print(f"Boltz-2 dual-state prediction")
    print(f"  Input files: {len(input_files)}")
    print(f"  Ligand: {ligand_path or 'None (apo only)'}")
    print(f"  Mode: {args.mode}")
    print(f"  Device: {args.device}")
    print()

    results = {}
    success = 0
    failed = 0

    for i, pf in enumerate(input_files, 1):
        name = pf.stem
        print(f"  [{i}/{len(input_files)}] {name} ... ", end="", flush=True)

        design_result = {"name": name}
        modes = []
        if args.mode in ("apo", "both"):
            modes.append("apo")
        if args.mode in ("holo", "both"):
            modes.append("holo")

        ok = True
        for mode in modes:
            yaml_path = write_boltz_yaml(pf, ligand_path, output_dir, mode)
            metrics = run_boltz_predict(yaml_path, output_dir, args.device, args.seed)

            if metrics is None:
                print(f"{mode}:FAIL ", end="")
                ok = False
            else:
                design_result[f"{mode}_metrics"] = metrics
                if mode == "holo":
                    dg = extract_affinity(metrics)
                    if dg is not None:
                        design_result["delta_g"] = dg

                # Look for output PDB
                out_subdir = output_dir / yaml_path.stem
                pdbs = list(out_subdir.rglob("*.pdb"))
                if pdbs:
                    design_result[f"{mode}_pdb"] = str(pdbs[0])

        if ok:
            success += 1
            dg_str = f"  ΔG={design_result.get('delta_g', 'N/A')}"
            print(f"OK{dg_str}")
        else:
            failed += 1
            print("FAILED")

        results[name] = design_result

    # Save results
    results_file = output_dir / "boltz2_results.json"
    results_file.write_text(json.dumps(results, indent=2))

    print(f"\n{'='*50}")
    print(f"  Success: {success}/{len(input_files)}")
    print(f"  Failed:  {failed}/{len(input_files)}")
    print(f"  Results: {results_file}")


if __name__ == "__main__":
    main()
