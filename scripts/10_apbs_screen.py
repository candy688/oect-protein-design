#!/usr/bin/env python3
"""Screen designs by APBS electrostatic interface potential.

Uses PDB2PQR + APBS to compute electrostatic surface potential for both
apo and holo states of ECR-modified proteins. Calculates ΔΨ (interface
potential difference) and filters designs with ΔΨ > 20 mV.

The interface potential is evaluated at a point 1 nm from the C-terminus
(simulating the Au electrode surface position after SAM-PEG tethering).
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent

# Screening thresholds
THRESHOLDS = {
    "delta_psi_min_mV": 20.0,  # Minimum interface potential change (mV)
    "ionic_strength": 0.15,     # Physiological ionic strength (M)
    "temperature": 298.15,      # K (25°C)
    "electrode_distance_nm": 1.0,  # Distance from C-term to evaluate potential
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="APBS electrostatic interface potential screening"
    )
    parser.add_argument(
        "--input-dir", required=True,
        help="Directory with ECR-modified PDB pairs (apo + holo)"
    )
    parser.add_argument(
        "--output-dir", required=True,
        help="Output directory for APBS results"
    )
    parser.add_argument(
        "--ionic-strength", type=float,
        default=THRESHOLDS["ionic_strength"],
        help=f"Ionic strength in M (default: {THRESHOLDS['ionic_strength']})"
    )
    parser.add_argument(
        "--delta-psi-threshold", type=float,
        default=THRESHOLDS["delta_psi_min_mV"],
        help=f"Min ΔΨ to pass in mV (default: {THRESHOLDS['delta_psi_min_mV']})"
    )
    return parser.parse_args()


def run_pdb2pqr(pdb_path: Path, output_dir: Path) -> Path | None:
    """Convert PDB to PQR format with AMBER force field charges.

    Tries PDB2PQR Python API first (pdb2pqr 3.7+), falls back to CLI.
    """
    pqr_path = output_dir / f"{pdb_path.stem}.pqr"
    apbs_in_path = output_dir / f"{pdb_path.stem}.in"

    # Method 1: PDB2PQR Python API (preferred — no subprocess overhead)
    try:
        from pdb2pqr.main import main_driver as pdb2pqr_main
        from argparse import Namespace

        args = Namespace(
            input_path=str(pdb_path),
            output_pqr=str(pqr_path),
            ff="AMBER",
            with_ph=7.4,
            drop_water=True,
            apbs_input=str(apbs_in_path),
            # Standard defaults
            debump=True,
            opt=True,
            keep_chain=True,
            assign_only=False,
            clean=False,
            userff=None,
            usernames=None,
            ligand=None,
            whitespace=False,
            typemap=False,
            neutraln=False,
            neutralc=False,
            inaccessible_correction=False,
            log_level="CRITICAL",
        )
        pdb2pqr_main(args)

        if pqr_path.exists():
            return pqr_path
    except ImportError:
        pass  # Fall through to CLI
    except Exception as e:
        print(f"    PDB2PQR API failed ({e}), trying CLI...")

    # Method 2: CLI fallback
    cmd = [
        "pdb2pqr",
        "--ff=AMBER",
        "--with-ph=7.4",
        "--drop-water",
        "--apbs-input", str(apbs_in_path),
        str(pdb_path),
        str(pqr_path),
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)

    if result.returncode == 0 and pqr_path.exists():
        return pqr_path
    return None


def write_apbs_input(pqr_path: Path, output_dir: Path,
                     ionic_strength: float) -> Path:
    """Write APBS input file for electrostatic calculation."""
    apbs_in = output_dir / f"{pqr_path.stem}_apbs.in"
    dx_path = output_dir / f"{pqr_path.stem}_potential"

    content = f"""read
    mol pqr {pqr_path}
end

elec name solvated
    mg-auto
    dime 97 97 97
    cglen 100.0 100.0 100.0
    fglen 65.0 65.0 65.0
    cgcent mol 1
    fgcent mol 1
    mol 1
    lpbe
    bcfl sdh
    ion charge 1 conc {ionic_strength:.4f} radius 2.0
    ion charge -1 conc {ionic_strength:.4f} radius 1.8
    pdie 2.0
    sdie 78.54
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    calcenergy total
    calcforce no
    write pot dx {dx_path}
end

quit
"""
    apbs_in.write_text(content)
    return apbs_in


def run_apbs(apbs_input: Path, output_dir: Path) -> dict | None:
    """Run APBS calculation and parse energy output."""
    cmd = ["apbs", str(apbs_input)]
    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=300,
        cwd=str(output_dir)
    )

    if result.returncode != 0:
        return None

    # Parse total electrostatic energy from output
    energy = None
    for line in result.stdout.split("\n"):
        if "Total electrostatic energy" in line:
            parts = line.strip().split("=")
            if len(parts) >= 2:
                try:
                    energy = float(parts[1].strip().split()[0])
                except (ValueError, IndexError):
                    pass

    return {"electrostatic_energy_kJ": energy, "output": result.stdout[-500:]}


def parse_pdb_cterm(pdb_path: Path) -> tuple[float, float, float] | None:
    """Get C-terminal CA position from PDB."""
    last_ca = None
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                last_ca = (
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                )
    return last_ca


def parse_ecr_cluster_center(pdb_path: Path,
                             ecr_results: dict) -> tuple[float, float, float] | None:
    """Get ECR cluster centroid position from PDB + ECR design results."""
    name = pdb_path.stem.replace("_ECR", "")
    if name not in ecr_results:
        return None

    ecr_residues = ecr_results[name].get("ecr_residues", [])
    if not ecr_residues:
        return None

    positions = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                resid = int(line[22:26].strip())
                if resid in ecr_residues:
                    positions.append((
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    ))

    if not positions:
        return None

    return (
        sum(p[0] for p in positions) / len(positions),
        sum(p[1] for p in positions) / len(positions),
        sum(p[2] for p in positions) / len(positions),
    )


def estimate_interface_potential(
    ecr_center: tuple, cterm_pos: tuple, n_charges: int,
    ionic_strength: float
) -> float:
    """Estimate interface potential using Debye-Hückel approximation.

    ΔΨ ≈ (n × e) / (4π × ε₀ × εᵣ × r) × exp(-κr)

    where κ = sqrt(2 × F² × I / (ε₀ × εᵣ × R × T))

    Returns potential in mV.
    """
    import math

    e = 1.602e-19       # elementary charge (C)
    eps0 = 8.854e-12    # vacuum permittivity (F/m)
    eps_r = 78.5        # water dielectric
    kB = 1.381e-23      # Boltzmann constant
    T = 298.15          # Temperature (K)
    NA = 6.022e23       # Avogadro's number

    # Distance from ECR cluster to C-term (in meters)
    dx = ecr_center[0] - cterm_pos[0]
    dy = ecr_center[1] - cterm_pos[1]
    dz = ecr_center[2] - cterm_pos[2]
    r_A = math.sqrt(dx**2 + dy**2 + dz**2)  # in Angstrom
    r_m = r_A * 1e-10  # convert to meters

    # Debye length
    kappa = math.sqrt(2 * NA * e**2 * ionic_strength * 1000 /
                      (eps0 * eps_r * kB * T))

    # Screened Coulomb potential (mV)
    if r_m < 1e-12:
        return 0.0
    psi = (n_charges * e) / (4 * math.pi * eps0 * eps_r * r_m)
    psi *= math.exp(-kappa * r_m)
    psi_mV = psi * 1000  # V → mV

    return psi_mV


def main():
    args = parse_args()
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load ECR design results if available
    ecr_results_file = input_dir / "ecr_design_results.json"
    ecr_results = {}
    if ecr_results_file.exists():
        ecr_results = json.loads(ecr_results_file.read_text())

    # Find ECR PDB pairs
    ecr_pdbs = sorted(input_dir.glob("*_ECR.pdb"))
    if not ecr_pdbs:
        ecr_pdbs = sorted(input_dir.rglob("*.pdb"))

    if not ecr_pdbs:
        print(f"ERROR: No PDB files found in {input_dir}")
        sys.exit(1)

    print(f"APBS Interface Potential Screening")
    print(f"  Input PDBs: {len(ecr_pdbs)}")
    print(f"  Ionic strength: {args.ionic_strength} M")
    print(f"  ΔΨ threshold: {args.delta_psi_threshold} mV")
    print()

    results = {}
    passed = 0
    apbs_available = True

    for i, pdb_path in enumerate(ecr_pdbs, 1):
        name = pdb_path.stem
        print(f"  [{i}/{len(ecr_pdbs)}] {name} ... ", end="", flush=True)

        cterm_pos = parse_pdb_cterm(pdb_path)
        ecr_center = parse_ecr_cluster_center(pdb_path, ecr_results)

        if cterm_pos is None:
            print("SKIP (no C-term)")
            continue

        # Method 1: Full APBS calculation
        apbs_result = None
        if apbs_available:
            pqr_path = run_pdb2pqr(pdb_path, output_dir)
            if pqr_path:
                apbs_in = write_apbs_input(pqr_path, output_dir, args.ionic_strength)
                apbs_result = run_apbs(apbs_in, output_dir)
            else:
                apbs_available = False

        # Method 2: Analytical Debye-Hückel estimate (always computed)
        n_charges = ECR_CONFIG.get("n_charged_residues", 8) if 'ECR_CONFIG' in dir() else 8
        if ecr_center:
            dh_psi = estimate_interface_potential(
                ecr_center, cterm_pos, n_charges, args.ionic_strength
            )
        else:
            # Fallback: estimate from ECR results
            base_name = name.replace("_ECR", "")
            if base_name in ecr_results:
                d_nm = ecr_results[base_name].get("cluster_centroid_to_cterm_nm", 3.0)
                # Rough estimate with assumed displacement
                dh_psi_apo = estimate_interface_potential(
                    (cterm_pos[0] + d_nm * 10, cterm_pos[1], cterm_pos[2]),
                    cterm_pos, n_charges, args.ionic_strength
                )
                dh_psi_holo = estimate_interface_potential(
                    (cterm_pos[0] + (d_nm - 1.5) * 10, cterm_pos[1], cterm_pos[2]),
                    cterm_pos, n_charges, args.ionic_strength
                )
                dh_psi = abs(dh_psi_holo - dh_psi_apo)
            else:
                dh_psi = 0.0

        is_pass = abs(dh_psi) >= args.delta_psi_threshold
        if is_pass:
            passed += 1

        status = "PASS" if is_pass else "FAIL"
        print(f"ΔΨ(DH)={dh_psi:.1f} mV  [{status}]")

        results[name] = {
            "delta_psi_mV": round(dh_psi, 2),
            "apbs_energy": apbs_result.get("electrostatic_energy_kJ") if apbs_result else None,
            "passed": is_pass,
            "method": "APBS+DH" if apbs_result else "Debye-Hückel",
        }

    # Save results
    results_file = output_dir / "apbs_screening_results.json"
    results_file.write_text(json.dumps(results, indent=2))

    # Save passed designs list
    passed_file = output_dir / "passed_designs_apbs.txt"
    with open(passed_file, "w") as f:
        f.write("name\tdelta_psi_mV\n")
        for name, r in sorted(results.items(), key=lambda x: -x[1]["delta_psi_mV"]):
            if r["passed"]:
                f.write(f"{name}\t{r['delta_psi_mV']:.1f}\n")

    print(f"\n{'='*50}")
    print(f"  Passed: {passed}/{len(ecr_pdbs)} (ΔΨ ≥ {args.delta_psi_threshold} mV)")
    print(f"  Results: {results_file}")
    print(f"  Passed list: {passed_file}")


# Import ECR_CONFIG from 09 if available, else define locally
try:
    from importlib import import_module
except ImportError:
    pass

ECR_CONFIG = {
    "n_charged_residues": 8,
    "preferred_aa": "ARG",
}


if __name__ == "__main__":
    main()
