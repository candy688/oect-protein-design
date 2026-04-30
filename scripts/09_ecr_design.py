#!/usr/bin/env python3
"""Engineer Charge Relay (ECR) module into designed proteins.

Plants a cluster of 6-8 charged residues (Arg/Lys) on the hinge-opposite
side of conformational-switch proteins. The ECR module enables direct
electrostatic coupling between protein conformational change and OECT
gate electrode surface potential.

Design rules:
  - Charge cluster: 6-8 positively charged residues (Arg preferred, Lys fallback)
  - Spatial constraint: cluster centroid ~3-4 nm from C-terminus in apo state
  - Displacement: cluster moves ≥1.5 nm upon conformational switch (apo→holo)
  - Debye matching: final holo distance to C-term ≤2 nm (within Debye length)
"""

import argparse
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent

# ECR design parameters
ECR_CONFIG = {
    "n_charged_residues": 8,         # Number of Arg/Lys to place
    "preferred_aa": "ARG",           # Arg > Lys (guanidinium has higher pKa)
    "fallback_aa": "LYS",
    "apo_distance_to_cterm": (3.0, 4.0),  # nm, from cluster centroid to C-term
    "holo_distance_to_cterm": (1.0, 2.0),  # nm, after conformational switch
    "min_displacement": 1.5,         # nm, minimum cluster movement
    "surface_exposure_min": 0.3,     # minimum SASA fraction for cluster residues
    "avoid_active_site_distance": 8.0,  # Å, don't place ECR near binding pocket
    "mutant_control_aa": "ALA",      # For ECR-mutant negative control
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Engineer Charge Relay (ECR) module into designed proteins"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory with designed protein PDBs (from Boltz-2 or RF3)"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for ECR-modified designs"
    )
    parser.add_argument(
        "--ligand-pdb",
        help="Ligand PDB to identify binding site (avoid placing ECR there)"
    )
    parser.add_argument(
        "--n-charged", type=int, default=ECR_CONFIG["n_charged_residues"],
        help=f"Number of charged residues (default: {ECR_CONFIG['n_charged_residues']})"
    )
    parser.add_argument(
        "--make-mutant-control", action="store_true", default=True,
        help="Also generate ECR-mutant (Ala) negative control"
    )
    return parser.parse_args()


def parse_pdb_atoms(pdb_path: Path) -> list[dict]:
    """Parse ATOM records from PDB file."""
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                atoms.append({
                    "serial": int(line[6:11].strip()),
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21],
                    "resid": int(line[22:26].strip()),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                    "line": line,
                })
    return atoms


def get_ca_positions(atoms: list[dict]) -> dict[int, tuple[float, float, float]]:
    """Extract Cα positions indexed by residue number."""
    ca = {}
    for a in atoms:
        if a["name"] == "CA":
            ca[a["resid"]] = (a["x"], a["y"], a["z"])
    return ca


def distance_3d(p1, p2) -> float:
    """Euclidean distance between two 3D points."""
    return sum((a - b) ** 2 for a, b in zip(p1, p2)) ** 0.5


def find_cterm_position(ca_positions: dict) -> tuple[int, tuple]:
    """Find C-terminal residue position."""
    max_resid = max(ca_positions.keys())
    return max_resid, ca_positions[max_resid]


def find_binding_site_center(atoms: list[dict], ligand_pdb: Path | None) -> tuple | None:
    """Estimate binding site center from ligand or pocket residues."""
    if ligand_pdb is None:
        return None

    lig_atoms = parse_pdb_atoms(ligand_pdb)
    if not lig_atoms:
        return None

    cx = sum(a["x"] for a in lig_atoms) / len(lig_atoms)
    cy = sum(a["y"] for a in lig_atoms) / len(lig_atoms)
    cz = sum(a["z"] for a in lig_atoms) / len(lig_atoms)
    return (cx, cy, cz)


def select_ecr_positions(ca_positions: dict, cterm_pos: tuple,
                         binding_center: tuple | None,
                         n_charged: int) -> list[int]:
    """Select residue positions for ECR charge cluster.

    Strategy:
    1. Find residues ~30-40Å from C-terminus (apo distance 3-4 nm)
    2. Exclude residues near binding site
    3. Prefer solvent-exposed positions (heuristic: not in protein core)
    4. Select n_charged best positions
    """
    candidates = []
    all_resids = sorted(ca_positions.keys())

    for resid, pos in ca_positions.items():
        d_cterm = distance_3d(pos, cterm_pos)

        # Target: 25-40Å from C-terminus (2.5-4.0 nm)
        if not (25.0 <= d_cterm <= 40.0):
            continue

        # Exclude near binding site
        if binding_center is not None:
            d_binding = distance_3d(pos, binding_center)
            if d_binding < ECR_CONFIG["avoid_active_site_distance"]:
                continue

        # Avoid first/last 10 residues
        if resid <= all_resids[0] + 10 or resid >= all_resids[-1] - 5:
            continue

        # Score: prefer positions that form a spatial cluster
        score = -abs(d_cterm - 32.5)  # Prefer ~32.5Å (sweet spot)
        candidates.append((resid, score, d_cterm))

    # Sort by score (highest first)
    candidates.sort(key=lambda x: x[1], reverse=True)

    if len(candidates) < n_charged:
        print(f"  WARNING: Only {len(candidates)} candidate positions, "
              f"need {n_charged}")
        return [c[0] for c in candidates]

    # Select spatially clustered residues
    selected = [candidates[0][0]]
    for resid, _, _ in candidates[1:]:
        if len(selected) >= n_charged:
            break
        # Prefer residues close to already selected (form cluster)
        min_dist = min(distance_3d(ca_positions[resid], ca_positions[s])
                       for s in selected)
        if 5.0 <= min_dist <= 15.0:  # 5-15Å separation within cluster
            selected.append(resid)

    # Fill remaining if needed
    for resid, _, _ in candidates:
        if len(selected) >= n_charged:
            break
        if resid not in selected:
            selected.append(resid)

    return sorted(selected[:n_charged])


def mutate_residue_in_pdb(pdb_lines: list[str], resid: int,
                          new_resname: str) -> list[str]:
    """Simple residue mutation by changing residue name in ATOM records.

    Keeps backbone atoms only; sidechain atoms are removed and must be
    rebuilt by repack_sidechains() afterward.
    """
    mutated = []
    for line in pdb_lines:
        if line.startswith("ATOM"):
            rid = int(line[22:26].strip())
            if rid == resid:
                # Keep backbone atoms (N, CA, C, O), change resname
                atom_name = line[12:16].strip()
                if atom_name in ("N", "CA", "C", "O"):
                    line = line[:17] + f"{new_resname:>3}" + line[20:]
                    mutated.append(line)
                # Skip sidechain atoms (will be rebuilt)
                continue
        mutated.append(line)
    return mutated


def repack_sidechains_pyrosetta(pdb_path: Path, ecr_positions: list[int],
                                pack_radius: float = 8.0) -> bool:
    """Repack sidechains at ECR positions using PyRosetta.

    Uses mutate_residue() with PackRotamersMover for proper rotamer
    sampling and clash resolution. Returns True on success.
    """
    try:
        import pyrosetta
        from pyrosetta.toolbox import mutate_residue
        from pyrosetta.rosetta.core.scoring import ScoreFunctionFactory

        pyrosetta.init("-mute all", silent=True)
        pose = pyrosetta.pose_from_pdb(str(pdb_path))
        scorefxn = ScoreFunctionFactory.create_score_function("ref2015")

        for resid in ecr_positions:
            # PyRosetta uses 1-based PDB numbering via pdb_info
            pose_resid = pose.pdb_info().pdb2pose("A", resid)
            if pose_resid == 0:
                # Try without chain specification
                pose_resid = resid
            mutate_residue(pose, pose_resid, "R", pack_radius=pack_radius,
                           pack_scorefxn=scorefxn)

        # Save repacked structure
        pose.dump_pdb(str(pdb_path))
        return True
    except (ImportError, Exception) as e:
        print(f"    PyRosetta repack failed: {e}")
        return False


def repack_sidechains_openmm(pdb_path: Path) -> bool:
    """Fallback sidechain rebuilding via OpenMM energy minimization.

    Uses PDBFixer to add missing sidechain atoms, then OpenMM
    energy minimization to resolve clashes. Returns True on success.
    """
    try:
        from pdbfixer import PDBFixer
        import openmm
        import openmm.app as app
        import openmm.unit as unit

        fixer = PDBFixer(filename=str(pdb_path))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(pH=7.4)

        forcefield = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
        system = forcefield.createSystem(
            fixer.topology,
            nonbondedMethod=app.NoCutoff,
            constraints=app.HBonds,
        )
        integrator = openmm.LangevinMiddleIntegrator(
            300 * unit.kelvin, 1 / unit.picoseconds, 0.002 * unit.picoseconds
        )
        simulation = app.Simulation(fixer.topology, system, integrator)
        simulation.context.setPositions(fixer.positions)
        simulation.minimizeEnergy(maxIterations=500)

        state = simulation.context.getState(getPositions=True)
        with open(pdb_path, "w") as f:
            app.PDBFile.writeFile(
                fixer.topology, state.getPositions(), f
            )
        return True
    except (ImportError, Exception) as e:
        print(f"    OpenMM minimization fallback failed: {e}")
        return False


def write_ecr_report(output_dir: Path, design_name: str,
                     ecr_positions: list[int], ca_positions: dict,
                     cterm_pos: tuple) -> dict:
    """Write ECR design report with distances and positions."""
    report = {
        "design": design_name,
        "ecr_residues": ecr_positions,
        "n_charged": len(ecr_positions),
        "charge_type": ECR_CONFIG["preferred_aa"],
        "distances_to_cterm_A": {},
        "cluster_centroid_to_cterm_A": None,
    }

    positions = []
    for resid in ecr_positions:
        pos = ca_positions[resid]
        d = distance_3d(pos, cterm_pos)
        report["distances_to_cterm_A"][str(resid)] = round(d, 1)
        positions.append(pos)

    # Cluster centroid
    if positions:
        cx = sum(p[0] for p in positions) / len(positions)
        cy = sum(p[1] for p in positions) / len(positions)
        cz = sum(p[2] for p in positions) / len(positions)
        centroid_dist = distance_3d((cx, cy, cz), cterm_pos)
        report["cluster_centroid_to_cterm_A"] = round(centroid_dist, 1)
        report["cluster_centroid_to_cterm_nm"] = round(centroid_dist / 10.0, 2)

    return report


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ligand_path = Path(args.ligand_pdb) if args.ligand_pdb else None
    binding_center = find_binding_site_center([], ligand_path) if ligand_path else None

    pdbs = sorted(input_dir.rglob("*.pdb"))
    if not pdbs:
        print(f"ERROR: No PDB files found in {input_dir}")
        sys.exit(1)

    print(f"ECR Charge Relay Module Design")
    print(f"  Input PDBs: {len(pdbs)}")
    print(f"  Charged residues: {args.n_charged} × {ECR_CONFIG['preferred_aa']}")
    print(f"  Mutant control: {args.make_mutant_control}")
    print()

    all_reports = {}
    success = 0

    for i, pdb_path in enumerate(pdbs, 1):
        name = pdb_path.stem
        print(f"  [{i}/{len(pdbs)}] {name}")

        atoms = parse_pdb_atoms(pdb_path)
        ca_positions = get_ca_positions(atoms)

        if len(ca_positions) < 30:
            print(f"    SKIP: too few residues ({len(ca_positions)})")
            continue

        cterm_resid, cterm_pos = find_cterm_position(ca_positions)

        # Select ECR positions
        ecr_positions = select_ecr_positions(
            ca_positions, cterm_pos, binding_center, args.n_charged
        )

        if len(ecr_positions) < args.n_charged // 2:
            print(f"    SKIP: insufficient ECR candidates ({len(ecr_positions)})")
            continue

        # Read PDB lines
        pdb_lines = pdb_path.read_text().splitlines(keepends=True)

        # Mutate to Arg
        ecr_pdb = pdb_lines[:]
        for resid in ecr_positions:
            ecr_pdb = mutate_residue_in_pdb(ecr_pdb, resid, ECR_CONFIG["preferred_aa"])

        ecr_path = output_dir / f"{name}_ECR.pdb"
        ecr_path.write_text("".join(ecr_pdb))

        # Repack sidechains: PyRosetta → OpenMM fallback
        print(f"    Repacking sidechains...", end=" ", flush=True)
        if repack_sidechains_pyrosetta(ecr_path, ecr_positions):
            print("OK (PyRosetta)")
        elif repack_sidechains_openmm(ecr_path):
            print("OK (OpenMM minimization)")
        else:
            print("WARN: no repacking (backbone-only mutants)")

        # Generate ECR-mutant control (Ala)
        if args.make_mutant_control:
            mut_pdb = pdb_lines[:]
            for resid in ecr_positions:
                mut_pdb = mutate_residue_in_pdb(
                    mut_pdb, resid, ECR_CONFIG["mutant_control_aa"]
                )
            mut_path = output_dir / f"{name}_ECR-mutant.pdb"
            mut_path.write_text("".join(mut_pdb))

            # Repack mutant control too
            if not repack_sidechains_pyrosetta(mut_path, ecr_positions):
                repack_sidechains_openmm(mut_path)

        # Report
        report = write_ecr_report(output_dir, name, ecr_positions,
                                  ca_positions, cterm_pos)
        all_reports[name] = report
        success += 1

        centroid_nm = report.get("cluster_centroid_to_cterm_nm", "?")
        print(f"    ECR positions: {ecr_positions}")
        print(f"    Cluster→C-term: {centroid_nm} nm")

    # Save all reports
    report_file = output_dir / "ecr_design_results.json"
    report_file.write_text(json.dumps(all_reports, indent=2))

    print(f"\n{'='*50}")
    print(f"  ECR designs: {success}/{len(pdbs)}")
    print(f"  ECR PDBs:    {output_dir}/*_ECR.pdb")
    if args.make_mutant_control:
        print(f"  Mutant ctrl: {output_dir}/*_ECR-mutant.pdb")
    print(f"  Report:      {report_file}")


if __name__ == "__main__":
    main()
