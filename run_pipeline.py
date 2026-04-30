#!/usr/bin/env python3
"""
Master Pipeline Runner for OECT Protein Design
Orchestrates the full PMEI computational pipeline:
  Phase 1: Ligand Prep → RFd3 → LigandMPNN → RF3/AF2 → Ranking
  Phase 2: Boltz-2 → Rosetta ΔΔG → (feeds back to ranking)
  Phase 3: ECR Design → APBS Screen → MD Validation
  Phase 4: Codon Optimization → Gene Synthesis Order

Usage:
  python run_pipeline.py --direction gaba   # Direction 1: GABA switch
  python run_pipeline.py --direction ab42   # Direction 2: Aβ trap
  python run_pipeline.py --direction both   # Both directions
  python run_pipeline.py --direction gaba --phase 3  # ECR/APBS/MD only
"""

import argparse
import subprocess
import sys
from pathlib import Path
from datetime import datetime

PROJECT_ROOT = Path(__file__).parent
SCRIPTS = PROJECT_ROOT / "scripts"
CONFIGS = PROJECT_ROOT / "configs"
DATA = PROJECT_ROOT / "data"


def run_step(step_name: str, cmd: list, cwd: Path = None):
    """Run a pipeline step with logging."""
    print(f"\n{'='*60}")
    print(f"[{datetime.now():%H:%M:%S}] Step: {step_name}")
    print(f"{'='*60}")

    result = subprocess.run(
        cmd, cwd=str(cwd or PROJECT_ROOT),
        capture_output=False
    )

    if result.returncode != 0:
        print(f"\n✗ Step '{step_name}' failed with code {result.returncode}")
        sys.exit(1)
    else:
        print(f"✓ Step '{step_name}' completed")


def run_gaba_pipeline(n_designs: int = 500, n_seq: int = 8):
    """Run Direction 1: GABA conformational switch pipeline."""
    print("\n" + "★" * 60)
    print("  Direction 1: GABA Conformational Switch Protein")
    print("★" * 60)

    target_dir = DATA / "results" / "gaba_switch"
    target_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Prepare GABA ligand
    run_step("Prepare GABA ligand", [
        sys.executable, str(SCRIPTS / "01_prep_ligands.py"),
        "--ligands", "gaba", "glutamate",
    ])

    # Step 2: RFdiffusion3 backbone generation
    run_step("RFd3 backbone generation (GABA)", [
        sys.executable, str(SCRIPTS / "02_run_rfd3.py"),
        "--config", str(CONFIGS / "gaba_switch.yaml"),
        "--n-designs", str(n_designs),
        "--output-dir", str(target_dir / "backbones"),
    ])

    # Step 3: LigandMPNN sequence design
    run_step("LigandMPNN sequence design (GABA)", [
        sys.executable, str(SCRIPTS / "03_run_ligandmpnn.py"),
        "--backbone-dir", str(target_dir / "backbones"),
        "--output-dir", str(target_dir / "sequences"),
        "--ligand", str(DATA / "ligands" / "gaba.pdb"),
        "--n-sequences", str(n_seq),
    ])

    # Step 4: AF2 screening
    run_step("AF2 structure validation (GABA)", [
        sys.executable, str(SCRIPTS / "04_run_af2_screen.py"),
        "--fasta-dir", str(target_dir / "sequences"),
        "--output-dir", str(target_dir / "af2_results"),
    ])

    # Step 7: Ranking
    run_step("Design ranking (GABA)", [
        sys.executable, str(SCRIPTS / "07_rank_designs.py"),
        "--results-dir", str(target_dir / "af2_results"),
        "--top-n", "20",
    ])

    # --- Phase 2: Binding validation ---

    # Step 5: Boltz-2 dual-state prediction
    run_step("Boltz-2 apo/holo prediction (GABA)", [
        sys.executable, str(SCRIPTS / "05_run_boltz2.py"),
        "--input-dir", str(target_dir / "af2_results"),
        "--output-dir", str(target_dir / "boltz2_results"),
        "--ligand", str(DATA / "ligands" / "gaba.sdf"),
    ])

    # Step 6: Rosetta ΔΔG binding energy
    run_step("Rosetta ΔΔG (GABA)", [
        sys.executable, str(SCRIPTS / "06_rosetta_ddg.py"),
        "--input-dir", str(target_dir / "boltz2_results"),
        "--output-dir", str(target_dir / "ddg_results"),
    ])

    # --- Phase 3: PMEI-specific ECR engineering ---

    # Step 9: ECR charge relay design
    run_step("ECR charge relay design (GABA)", [
        sys.executable, str(SCRIPTS / "09_ecr_design.py"),
        "--input-dir", str(target_dir / "boltz2_results"),
        "--output-dir", str(target_dir / "ecr_designs"),
        "--ligand-pdb", str(DATA / "ligands" / "gaba.pdb"),
    ])

    # Step 10: APBS electrostatic screening
    run_step("APBS interface potential screen (GABA)", [
        sys.executable, str(SCRIPTS / "10_apbs_screen.py"),
        "--input-dir", str(target_dir / "ecr_designs"),
        "--output-dir", str(target_dir / "apbs_results"),
    ])

    # Step 11: OpenMM MD validation
    run_step("MD conformational switch validation (GABA)", [
        sys.executable, str(SCRIPTS / "11_md_switch.py"),
        "--input-dir", str(target_dir / "ecr_designs"),
        "--output-dir", str(target_dir / "md_results"),
        "--ligand-pdb", str(DATA / "ligands" / "gaba.pdb"),
        "--ecr-results", str(target_dir / "ecr_designs" / "ecr_design_results.json"),
    ])

    # --- Phase 4: Experimental preparation ---

    # Step 8: Codon optimization for E. coli expression
    run_step("Codon optimization (GABA)", [
        sys.executable, str(SCRIPTS / "08_codon_optimize.py"),
        "--input-dir", str(target_dir / "af2_results"),
        "--output-dir", str(target_dir / "codon_optimized"),
    ])


def run_ab42_pipeline(n_designs: int = 500, n_seq: int = 8):
    """Run Direction 2: Aβ42 oligomer trap pipeline."""
    print("\n" + "★" * 60)
    print("  Direction 2: Aβ42 Oligomer Trap Protein")
    print("★" * 60)

    target_dir = DATA / "results" / "ab42_trap"
    target_dir.mkdir(parents=True, exist_ok=True)

    # Step 2: RFdiffusion3 binder design
    run_step("RFd3 binder design (Aβ42)", [
        sys.executable, str(SCRIPTS / "02_run_rfd3.py"),
        "--config", str(CONFIGS / "ab_trap.yaml"),
        "--n-designs", str(n_designs),
        "--output-dir", str(target_dir / "backbones"),
    ])

    # Step 3: LigandMPNN sequence design
    run_step("LigandMPNN sequence design (Aβ42)", [
        sys.executable, str(SCRIPTS / "03_run_ligandmpnn.py"),
        "--backbone-dir", str(target_dir / "backbones"),
        "--output-dir", str(target_dir / "sequences"),
        "--n-sequences", str(n_seq),
    ])

    # Step 4: AF2 screening
    run_step("AF2 structure validation (Aβ42)", [
        sys.executable, str(SCRIPTS / "04_run_af2_screen.py"),
        "--fasta-dir", str(target_dir / "sequences"),
        "--output-dir", str(target_dir / "af2_results"),
    ])

    # Step 7: Ranking
    run_step("Design ranking (Aβ42)", [
        sys.executable, str(SCRIPTS / "07_rank_designs.py"),
        "--results-dir", str(target_dir / "af2_results"),
        "--top-n", "20",
    ])

    # --- Phase 2: Binding validation ---

    # Step 5: Boltz-2 dual-state prediction
    run_step("Boltz-2 apo/holo prediction (Aβ42)", [
        sys.executable, str(SCRIPTS / "05_run_boltz2.py"),
        "--input-dir", str(target_dir / "af2_results"),
        "--output-dir", str(target_dir / "boltz2_results"),
    ])

    # Step 6: Rosetta ΔΔG binding energy
    run_step("Rosetta ΔΔG (Aβ42)", [
        sys.executable, str(SCRIPTS / "06_rosetta_ddg.py"),
        "--input-dir", str(target_dir / "boltz2_results"),
        "--output-dir", str(target_dir / "ddg_results"),
    ])

    # --- Phase 3: PMEI-specific ECR engineering ---

    # Step 9: ECR charge relay design
    run_step("ECR charge relay design (Aβ42)", [
        sys.executable, str(SCRIPTS / "09_ecr_design.py"),
        "--input-dir", str(target_dir / "boltz2_results"),
        "--output-dir", str(target_dir / "ecr_designs"),
    ])

    # Step 10: APBS electrostatic screening
    run_step("APBS interface potential screen (Aβ42)", [
        sys.executable, str(SCRIPTS / "10_apbs_screen.py"),
        "--input-dir", str(target_dir / "ecr_designs"),
        "--output-dir", str(target_dir / "apbs_results"),
    ])

    # Step 11: OpenMM MD validation
    run_step("MD conformational switch validation (Aβ42)", [
        sys.executable, str(SCRIPTS / "11_md_switch.py"),
        "--input-dir", str(target_dir / "ecr_designs"),
        "--output-dir", str(target_dir / "md_results"),
        "--ecr-results", str(target_dir / "ecr_designs" / "ecr_design_results.json"),
    ])

    # --- Phase 4: Experimental preparation ---

    # Step 8: Codon optimization for E. coli expression
    run_step("Codon optimization (Aβ42)", [
        sys.executable, str(SCRIPTS / "08_codon_optimize.py"),
        "--input-dir", str(target_dir / "af2_results"),
        "--output-dir", str(target_dir / "codon_optimized"),
    ])


def main():
    parser = argparse.ArgumentParser(description="OECT Protein Design Pipeline")
    parser.add_argument("--direction", choices=["gaba", "ab42", "both"],
                       default="both", help="Which direction(s) to run")
    parser.add_argument("--phase", type=int, choices=[1, 2, 3, 4],
                       help="Run only a specific phase (default: all)")
    parser.add_argument("--n-designs", type=int, default=500,
                       help="Number of RFd3 backbone designs")
    parser.add_argument("--n-sequences", type=int, default=8,
                       help="Sequences per backbone")
    args = parser.parse_args()

    print(f"OECT Protein Design Pipeline")
    print(f"Started: {datetime.now():%Y-%m-%d %H:%M:%S}")
    print(f"Direction: {args.direction}")
    print(f"Machine: M4 Max 128GB MPS")

    if args.direction in ("gaba", "both"):
        run_gaba_pipeline(args.n_designs, args.n_sequences)
    if args.direction in ("ab42", "both"):
        run_ab42_pipeline(args.n_designs, args.n_sequences)

    print(f"\n{'='*60}")
    print(f"Pipeline complete: {datetime.now():%Y-%m-%d %H:%M:%S}")
    print(f"{'='*60}")


if __name__ == "__main__":
    main()
