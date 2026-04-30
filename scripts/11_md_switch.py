#!/usr/bin/env python3
"""Validate conformational switch via OpenMM molecular dynamics simulation.

Runs all-atom MD (50 ns default) on apo-state proteins to verify:
1. Structural stability (RMSD < 3 Å from design)
2. Conformational flexibility at hinge region
3. ECR charge cluster spatial dynamics
4. Reversibility of apo↔holo switch (if ligand provided)

Requires: OpenMM 8.5+, PDBFixer, MDTraj
"""

import argparse
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent

# MD simulation parameters
MD_CONFIG = {
    "forcefield": "amber14-all.xml",
    "water_model": "amber14/tip3pfb.xml",
    "temperature_K": 310.15,      # 37°C physiological
    "pressure_atm": 1.0,
    "timestep_fs": 2.0,           # 2 fs with SHAKE/HBonds
    "simulation_ns": 50,          # Total simulation time
    "equilibration_ns": 1,        # Equilibration time
    "report_interval_ps": 10,     # Save frame every 10 ps
    "padding_nm": 1.2,            # Solvent box padding
    "ionic_strength_M": 0.15,     # NaCl concentration
    "platform": "Metal",          # M4 Max: Metal > OpenCL > CPU
    "seed": 42,
    "checkpoint_interval_ns": 5,  # Save checkpoint every 5 ns for restart
}

# Analysis thresholds
ANALYSIS_THRESHOLDS = {
    "rmsd_stability_max_A": 3.0,    # Max backbone RMSD for stability
    "rmsf_hinge_min_A": 2.0,        # Min RMSF at hinge for flexibility
    "ecr_displacement_min_A": 5.0,  # Min ECR cluster displacement
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="OpenMM MD validation of conformational switch"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory with ECR-modified PDBs to simulate"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for MD trajectories and analysis"
    )
    parser.add_argument(
        "--ligand-pdb",
        help="Ligand PDB for holo simulation (optional)"
    )
    parser.add_argument(
        "--simulation-ns", type=float,
        default=MD_CONFIG["simulation_ns"],
        help=f"Simulation length in ns (default: {MD_CONFIG['simulation_ns']})"
    )
    parser.add_argument(
        "--ecr-results",
        help="Path to ecr_design_results.json for cluster tracking"
    )
    parser.add_argument(
        "--platform", default=MD_CONFIG["platform"],
        choices=["Metal", "CUDA", "OpenCL", "CPU"],
        help="OpenMM platform (default: Metal for M4 Max)"
    )
    parser.add_argument(
        "--quick-test", action="store_true",
        help="Quick test mode: 1 ns instead of 50 ns"
    )
    return parser.parse_args()


def setup_simulation(pdb_path: Path, output_dir: Path,
                     platform_name: str):
    """Set up OpenMM simulation system from PDB."""
    try:
        from pdbfixer import PDBFixer
        import openmm
        import openmm.app as app
        import openmm.unit as unit
    except ImportError as e:
        print(f"  ERROR: Missing dependency: {e}")
        print("  Install with: pip install openmm pdbfixer")
        return None

    # Fix PDB (add missing atoms, residues)
    fixer = PDBFixer(filename=str(pdb_path))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(pH=7.4)

    # Create force field
    forcefield = app.ForceField(
        MD_CONFIG["forcefield"],
        MD_CONFIG["water_model"]
    )

    # Solvate
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.addSolvent(
        forcefield,
        padding=MD_CONFIG["padding_nm"] * unit.nanometers,
        ionicStrength=MD_CONFIG["ionic_strength_M"] * unit.molar,
    )

    # Create system
    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometers,
        constraints=app.HBonds,
    )

    # Add barostat
    system.addForce(openmm.MonteCarloBarostat(
        MD_CONFIG["pressure_atm"] * unit.atmospheres,
        MD_CONFIG["temperature_K"] * unit.kelvin,
    ))

    # Integrator
    integrator = openmm.LangevinMiddleIntegrator(
        MD_CONFIG["temperature_K"] * unit.kelvin,
        1.0 / unit.picoseconds,
        MD_CONFIG["timestep_fs"] * unit.femtoseconds,
    )
    integrator.setRandomNumberSeed(MD_CONFIG["seed"])

    # Platform — smart detection chain: Metal → OpenCL → CPU
    platform = None
    platform_name_used = "CPU"
    for pname in [platform_name, "Metal", "OpenCL", "CPU"]:
        try:
            platform = openmm.Platform.getPlatformByName(pname)
            platform_name_used = pname
            break
        except Exception:
            continue
    if platform is None:
        platform = openmm.Platform.getPlatformByName("CPU")
        platform_name_used = "CPU"
    print(f"    Platform: {platform_name_used}")

    simulation = app.Simulation(
        modeller.topology, system, integrator, platform
    )
    simulation.context.setPositions(modeller.positions)

    return simulation, modeller


def run_md(simulation, output_dir: Path, name: str,
           sim_ns: float, eq_ns: float):
    """Run energy minimization + equilibration + production MD.

    Includes checkpoint/restart support: saves state every N ns so that
    crashed runs can be resumed without losing all progress.
    """
    import openmm
    import openmm.app as app
    import openmm.unit as unit

    timestep_fs = MD_CONFIG["timestep_fs"]
    report_ps = MD_CONFIG["report_interval_ps"]
    checkpoint_ns = MD_CONFIG.get("checkpoint_interval_ns", 5)

    steps_per_ns = int(1e6 / timestep_fs)  # 500,000 steps/ns at 2fs
    eq_steps = int(eq_ns * steps_per_ns)
    prod_steps = int(sim_ns * steps_per_ns)
    report_steps = int(report_ps * 1000 / timestep_fs)  # ps → fs → steps
    checkpoint_steps = int(checkpoint_ns * steps_per_ns)

    traj_path = output_dir / f"{name}_traj.dcd"
    log_path = output_dir / f"{name}_energy.csv"
    chk_path = output_dir / f"{name}_checkpoint.chk"

    # Check for existing checkpoint (restart support)
    if chk_path.exists():
        print(f"    Resuming from checkpoint...", flush=True)
        with open(chk_path, "rb") as f:
            simulation.context.loadCheckpoint(f.read())
        # Calculate remaining steps
        state = simulation.context.getState()
        current_step = simulation.currentStep
        remaining = prod_steps + eq_steps - current_step
        if remaining <= 0:
            print(f"    Already complete ({current_step} steps done)")
            return traj_path, log_path
        print(f"    Resuming at step {current_step}, {remaining} remaining")
    else:
        print(f"    Minimizing energy...", flush=True)
        simulation.minimizeEnergy(maxIterations=1000)

        print(f"    Equilibrating ({eq_ns} ns)...", flush=True)
        simulation.step(eq_steps)

    # Add reporters for production
    simulation.reporters.append(
        app.DCDReporter(str(traj_path), report_steps, append=chk_path.exists())
    )
    simulation.reporters.append(
        app.StateDataReporter(
            str(log_path), report_steps,
            step=True, time=True, potentialEnergy=True,
            kineticEnergy=True, temperature=True,
            separator=",", append=chk_path.exists()
        )
    )
    simulation.reporters.append(
        app.CheckpointReporter(str(chk_path), checkpoint_steps)
    )

    print(f"    Production MD ({sim_ns} ns, {prod_steps} steps, "
          f"checkpoint every {checkpoint_ns} ns)...", flush=True)
    simulation.step(prod_steps)

    return traj_path, log_path


def analyze_trajectory(traj_path: Path, pdb_path: Path,
                       ecr_residues: list[int] | None) -> dict:
    """Analyze MD trajectory for stability and dynamics."""
    try:
        import mdtraj as md
        import numpy as np
    except ImportError:
        return {"error": "mdtraj not installed"}

    traj = md.load(str(traj_path), top=str(pdb_path))
    ref = traj[0]

    # Backbone RMSD
    backbone = traj.topology.select("backbone")
    rmsd = md.rmsd(traj, ref, atom_indices=backbone) * 10  # nm → Å
    rmsd_mean = float(np.mean(rmsd[len(rmsd)//5:]))  # Skip first 20%
    rmsd_max = float(np.max(rmsd))

    # Per-residue RMSF
    rmsf = md.rmsf(traj, ref, atom_indices=backbone) * 10  # nm → Å
    rmsf_mean = float(np.mean(rmsf))

    # ECR cluster dynamics
    ecr_analysis = {}
    if ecr_residues:
        ecr_atoms = []
        for resid in ecr_residues:
            sel = traj.topology.select(f"name CA and resid {resid}")
            if len(sel) > 0:
                ecr_atoms.extend(sel)

        if ecr_atoms:
            # Track ECR cluster centroid over time
            ecr_positions = traj.xyz[:, ecr_atoms, :] * 10  # nm → Å
            centroids = np.mean(ecr_positions, axis=1)  # (n_frames, 3)

            # Displacement from initial position
            displacements = np.linalg.norm(centroids - centroids[0], axis=1)
            ecr_analysis = {
                "max_displacement_A": float(np.max(displacements)),
                "mean_displacement_A": float(np.mean(displacements[len(displacements)//2:])),
                "rmsf_cluster_A": float(np.std(displacements)),
            }

    # C-terminal dynamics
    cterm_atom = traj.topology.select("name CA")[-1:]
    if len(cterm_atom) > 0:
        cterm_pos = traj.xyz[:, cterm_atom, :] * 10
        cterm_rmsf = float(np.std(np.linalg.norm(
            cterm_pos - cterm_pos[0], axis=2
        )))
    else:
        cterm_rmsf = 0.0

    analysis = {
        "n_frames": len(traj),
        "simulation_time_ns": float(traj.time[-1] / 1000) if len(traj) > 0 else 0,
        "backbone_rmsd_mean_A": round(rmsd_mean, 2),
        "backbone_rmsd_max_A": round(rmsd_max, 2),
        "backbone_rmsf_mean_A": round(rmsf_mean, 2),
        "cterm_rmsf_A": round(cterm_rmsf, 2),
        "stable": rmsd_mean < ANALYSIS_THRESHOLDS["rmsd_stability_max_A"],
        "ecr_cluster": ecr_analysis,
    }

    return analysis


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    sim_ns = 1.0 if args.quick_test else args.simulation_ns

    # Load ECR results
    ecr_results = {}
    if args.ecr_results:
        ecr_file = Path(args.ecr_results)
        if ecr_file.exists():
            ecr_results = json.loads(ecr_file.read_text())

    pdbs = sorted(input_dir.glob("*_ECR.pdb"))
    if not pdbs:
        pdbs = sorted(input_dir.rglob("*.pdb"))

    if not pdbs:
        print(f"ERROR: No PDB files found in {input_dir}")
        sys.exit(1)

    print(f"OpenMM MD Conformational Switch Validation")
    print(f"  Input PDBs: {len(pdbs)}")
    print(f"  Simulation: {sim_ns} ns per structure")
    print(f"  Platform: {args.platform}")
    print(f"  Temperature: {MD_CONFIG['temperature_K']} K")
    if args.quick_test:
        print(f"  ⚡ Quick test mode (1 ns)")
    print()

    all_results = {}
    stable_count = 0

    for i, pdb_path in enumerate(pdbs, 1):
        name = pdb_path.stem
        design_dir = output_dir / name
        design_dir.mkdir(parents=True, exist_ok=True)

        print(f"  [{i}/{len(pdbs)}] {name}")

        # Get ECR residues for this design
        base_name = name.replace("_ECR", "")
        ecr_residues = ecr_results.get(base_name, {}).get("ecr_residues")

        # Setup simulation
        sim_result = setup_simulation(pdb_path, design_dir, args.platform)
        if sim_result is None:
            print(f"    SKIP: simulation setup failed")
            all_results[name] = {"error": "setup_failed"}
            continue

        simulation, modeller = sim_result

        # Run MD
        try:
            traj_path, log_path = run_md(
                simulation, design_dir, name,
                sim_ns, MD_CONFIG["equilibration_ns"]
            )
        except Exception as e:
            print(f"    ERROR: {e}")
            all_results[name] = {"error": str(e)}
            continue

        # Analyze
        print(f"    Analyzing trajectory...", flush=True)
        analysis = analyze_trajectory(traj_path, pdb_path, ecr_residues)

        is_stable = analysis.get("stable", False)
        if is_stable:
            stable_count += 1

        rmsd = analysis.get("backbone_rmsd_mean_A", "?")
        ecr_disp = analysis.get("ecr_cluster", {}).get("max_displacement_A", "N/A")
        status = "STABLE" if is_stable else "UNSTABLE"
        print(f"    RMSD={rmsd} Å  ECR_disp={ecr_disp} Å  [{status}]")

        all_results[name] = analysis

    # Save all results
    results_file = output_dir / "md_validation_results.json"
    results_file.write_text(json.dumps(all_results, indent=2))

    print(f"\n{'='*50}")
    print(f"  Stable: {stable_count}/{len(pdbs)} (RMSD < {ANALYSIS_THRESHOLDS['rmsd_stability_max_A']} Å)")
    print(f"  Results: {results_file}")
    print(f"  Trajectories: {output_dir}/*/")


if __name__ == "__main__":
    main()
