"""
Step 02: Run RFdiffusion3 for backbone generation
Uses the `rfd3` CLI with Hydra config and JSON input specifications.

Supports two modes:
  - Direction 1 (GABA switch): Small-molecule binder design (buried pocket)
  - Direction 2 (Aβ trap): Protein-peptide binder design (hotspot-guided)

Usage:
  python 02_run_rfd3.py --input configs/ab42_binder_rfd3.json --n-batches 10
  python 02_run_rfd3.py --input configs/gaba_binder_rfd3.json --n-batches 10
"""

import argparse
import json
import subprocess
import os
from pathlib import Path
from datetime import datetime


PROJECT_ROOT = Path(__file__).parent.parent


def run_rfd3(input_json: Path, out_dir: Path, n_batches: int = 10,
             skip_existing: bool = True, dump_trajectories: bool = False):
    """Run RFdiffusion3 via the `rfd3` CLI."""

    with open(input_json) as f:
        configs = json.load(f)

    print(f"\n{'='*60}")
    print(f"RFdiffusion3 Design")
    print(f"Input: {input_json}")
    print(f"Configs: {list(configs.keys())}")
    print(f"Batches per config: {n_batches}")
    print(f"Output: {out_dir}")
    print(f"{'='*60}\n")

    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(exist_ok=True)

    results = {}
    for config_name in configs:
        config_out = out_dir / config_name
        config_out.mkdir(parents=True, exist_ok=True)

        cmd = [
            "rfd3",
            f"out_dir={config_out}",
            f"inputs={input_json}",
            f"skip_existing={'True' if skip_existing else 'False'}",
            f"dump_trajectories={'True' if dump_trajectories else 'False'}",
            "prevalidate_inputs=True",
        ]

        log_file = log_dir / f"rfd3_{config_name}_{datetime.now():%Y%m%d_%H%M%S}.log"
        print(f"  Running: {config_name}")
        print(f"  Command: {' '.join(cmd)}")
        print(f"  Log: {log_file}")

        with open(log_file, "w") as log:
            result = subprocess.run(
                cmd, stdout=log, stderr=subprocess.STDOUT,
                cwd=str(PROJECT_ROOT),
                env={**os.environ, "FOUNDRY_DEBUG": "0"},
            )

        pdbs = list(config_out.glob("**/*.pdb"))
        if result.returncode == 0 and pdbs:
            print(f"  ✓ {config_name}: {len(pdbs)} PDB files generated")
            results[config_name] = {"status": "success", "n_pdbs": len(pdbs)}
        else:
            print(f"  ✗ {config_name}: failed (exit={result.returncode}). See {log_file}")
            results[config_name] = {"status": "failed", "log": str(log_file)}

    # Summary
    print(f"\n{'='*60}")
    print("Summary:")
    for name, res in results.items():
        status = "✓" if res["status"] == "success" else "✗"
        info = f"{res.get('n_pdbs', 0)} designs" if res["status"] == "success" else f"see {res.get('log')}"
        print(f"  {status} {name}: {info}")
    print(f"{'='*60}")

    return results


def main():
    parser = argparse.ArgumentParser(description="Run RFdiffusion3 backbone generation")
    parser.add_argument("--input", type=Path, required=True,
                       help="RFd3 input JSON (e.g., configs/ab42_binder_rfd3.json)")
    parser.add_argument("--out-dir", type=Path, default=None,
                       help="Output directory (default: data/results/<direction>/backbones)")
    parser.add_argument("--n-batches", type=int, default=10,
                       help="Number of design batches")
    parser.add_argument("--dump-trajectories", action="store_true",
                       help="Save diffusion trajectories (large files)")
    args = parser.parse_args()

    if args.out_dir is None:
        stem = args.input.stem.replace("_rfd3", "")
        args.out_dir = PROJECT_ROOT / "data" / "results" / stem / "backbones"

    run_rfd3(args.input, args.out_dir, args.n_batches, dump_trajectories=args.dump_trajectories)


if __name__ == "__main__":
    main()
