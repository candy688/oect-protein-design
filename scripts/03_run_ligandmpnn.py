"""
Step 03: Run LigandMPNN / ProteinMPNN for sequence design
Takes RFdiffusion3 backbone PDBs → generates amino acid sequences.

Uses the `mpnn` CLI from Foundry.

Usage:
  python 03_run_ligandmpnn.py --backbone-dir data/results/ab42_binder/backbones --output-dir data/results/ab42_binder/sequences
  python 03_run_ligandmpnn.py --backbone-dir data/results/gaba_binder/backbones --output-dir data/results/gaba_binder/sequences --model-type ligand_mpnn
"""

import argparse
import subprocess
import os
from pathlib import Path
from datetime import datetime


PROJECT_ROOT = Path(__file__).parent.parent


def resolve_checkpoint_dir(explicit_dir: Path | None = None) -> Path:
    """Resolve the checkpoint directory from CLI, environment, or the legacy default."""
    if explicit_dir is not None:
        return explicit_dir

    env_value = os.environ.get("FOUNDRY_CHECKPOINT_DIRS")
    if env_value:
        first_path = env_value.split(os.pathsep)[0].strip()
        if first_path:
            return Path(first_path)

    return Path.home() / ".foundry" / "checkpoints"


def run_mpnn(backbone_dir: Path, output_dir: Path,
             model_type: str = "ligand_mpnn",
             n_batches: int = 8, seed: int = 42,
             checkpoint_dir: Path | None = None):
    """Run ProteinMPNN/LigandMPNN via the `mpnn` CLI."""
    output_dir.mkdir(parents=True, exist_ok=True)
    backbones = sorted(backbone_dir.glob("**/*.pdb"))
    print(f"\n{'='*60}")
    print(f"MPNN Sequence Design ({model_type})")
    print(f"Backbones: {len(backbones)} PDB files")
    print(f"Sequences per backbone: {n_batches}")
    print(f"Total expected: {len(backbones) * n_batches}")
    print(f"Output: {output_dir}")
    print(f"{'='*60}\n")

    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(exist_ok=True)

    success = 0
    failed = 0

    for i, bb_pdb in enumerate(backbones):
        name = bb_pdb.stem
        bb_out = output_dir / name
        bb_out.mkdir(parents=True, exist_ok=True)

        ckpt_map = {
            "protein_mpnn": "proteinmpnn_v_48_020.pt",
            "ligand_mpnn": "ligandmpnn_v_32_010_25.pt",
        }
        ckpt_dir = resolve_checkpoint_dir(checkpoint_dir)
        ckpt_path = ckpt_dir / ckpt_map[model_type]

        cmd = [
            "mpnn",
            "--structure_path", str(bb_pdb),
            "--out_directory", str(bb_out),
            "--model_type", model_type,
            "--checkpoint_path", str(ckpt_path),
            "--is_legacy_weights", "True",
            "--number_of_batches", str(n_batches),
            "--seed", str(seed),
        ]

        result = subprocess.run(cmd, capture_output=True, text=True)

        if result.returncode == 0:
            success += 1
            if (i + 1) % 50 == 0 or i == 0:
                print(f"  [{i+1}/{len(backbones)}] {name} ✓")
        else:
            failed += 1
            if failed <= 5:
                print(f"  [{i+1}/{len(backbones)}] {name} ✗: {result.stderr[:200]}")

    # Count output files
    fastas = list(output_dir.glob("**/*.fa")) + list(output_dir.glob("**/*.fasta"))
    print(f"\n{'='*60}")
    print(f"Results: {success} succeeded, {failed} failed")
    print(f"FASTA files: {len(fastas)}")
    print(f"{'='*60}")

    return output_dir


def main():
    parser = argparse.ArgumentParser(description="Run LigandMPNN/ProteinMPNN sequence design")
    parser.add_argument("--backbone-dir", type=Path, required=True,
                       help="Directory with RFd3 backbone PDBs")
    parser.add_argument("--output-dir", type=Path, required=True,
                       help="Output directory for sequences")
    parser.add_argument("--model-type", type=str, default="ligand_mpnn",
                       choices=["protein_mpnn", "ligand_mpnn"],
                       help="Model type (default: ligand_mpnn)")
    parser.add_argument("--n-batches", type=int, default=8,
                       help="Sequence batches per backbone (default: 8)")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--checkpoint-dir", type=Path, default=None,
                       help="Checkpoint directory; defaults to FOUNDRY_CHECKPOINT_DIRS or ~/.foundry/checkpoints")
    args = parser.parse_args()

    run_mpnn(
        args.backbone_dir,
        args.output_dir,
        args.model_type,
        args.n_batches,
        args.seed,
        args.checkpoint_dir,
    )


if __name__ == "__main__":
    main()
