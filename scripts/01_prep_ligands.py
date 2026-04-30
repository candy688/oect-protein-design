"""Prepare canonical ligand inputs for ODesign and downstream screening."""

import argparse
import json
from pathlib import Path

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors
except ImportError:
    print("RDKit not installed. Install with: conda install -c conda-forge rdkit")
    raise


LIGANDS = {
    "gaba": {
        "smiles": "[NH3+]CCCC(=O)[O-]",
        "name": "gamma-aminobutyric acid",
        "mw": 103.12,
        "notes": "Zwitterionic at physiological pH. Key interactions: COO- with Arg/Lys, NH3+ with Asp/Glu",
    },
    "dopamine": {
        "smiles": "NCCc1ccc(O)c(O)c1",
        "name": "dopamine",
        "mw": 153.18,
        "notes": "Catechol + ethylamine. Reference for selectivity testing."
    },
    "glutamate": {
        "smiles": "N[C@@H](CCC(=O)O)C(=O)O",
        "name": "L-glutamic acid",
        "mw": 147.13,
        "notes": "Excitatory neurotransmitter. Cross-reactivity target for GABA switch."
    },
    "ascorbic_acid": {
        "smiles": "OC[C@@H](O)[C@H]1OC(=O)C(O)=C1O",
        "name": "L-ascorbic acid",
        "mw": 176.12,
        "notes": "Common interferent in electrochemical sensing."
    },
}


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "data" / "ligands"
DEFAULT_MANIFEST = PROJECT_ROOT / "outputs" / "stage_A_odesign" / "ligand_manifest.json"


def prepare_ligand(smiles: str, name: str, output_dir: Path, n_conformers: int = 10) -> dict:
    """Generate 3D conformers for a ligand and retain the lowest-energy conformer."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    mol = Chem.AddHs(mol)
    conformer_ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n_conformers, randomSeed=42))
    if not conformer_ids:
        raise ValueError(f"Could not embed any conformers for {name}")

    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    optimization_results = AllChem.MMFFOptimizeMoleculeConfs(
        mol,
        mmffVariant="MMFF94s",
    )
    energies = []
    for conf_id, (_, energy) in zip(conformer_ids, optimization_results):
        energies.append((conf_id, float(energy)))
    best_conf_id, best_energy = min(energies, key=lambda item: item[1])

    # Save lowest energy conformer as SDF
    sdf_path = output_dir / f"{name}.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol, confId=best_conf_id)
    writer.close()

    # Save as PDB for downstream structure tools
    pdb_path = output_dir / f"{name}.pdb"
    Chem.MolToPDBFile(mol, str(pdb_path), confId=best_conf_id)

    metadata = {
        "name": name,
        "canonical_smiles": Chem.MolToSmiles(Chem.MolFromSmiles(smiles)),
        "n_conformers_requested": n_conformers,
        "n_conformers_embedded": len(conformer_ids),
        "selected_conf_id": best_conf_id,
        "selected_mmff94s_energy": best_energy,
        "sdf_path": str(sdf_path),
        "pdb_path": str(pdb_path),
    }
    (output_dir / f"{name}.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")

    mw = Descriptors.MolWt(mol)
    print(f"  {name}: MW={mw:.1f}, conf={best_conf_id}, E={best_energy:.3f}")
    return metadata


def main():
    parser = argparse.ArgumentParser(description="Prepare ligand 3D structures")
    parser.add_argument("--ligands", nargs="+", default=["gaba", "glutamate"],
                       choices=list(LIGANDS.keys()),
                       help="Ligands to prepare")
    parser.add_argument("--output-dir", type=Path,
                       default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--n-conformers", type=int, default=10)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Preparing ligands: {args.ligands}")
    print(f"Output dir: {args.output_dir}")

    manifest = {}
    for lig_name in args.ligands:
        lig = LIGANDS[lig_name]
        print(f"\n--- {lig['name']} ---")
        print(f"  SMILES: {lig['smiles']}")
        print(f"  Notes: {lig['notes']}")
        metadata = prepare_ligand(lig["smiles"], lig_name, args.output_dir, args.n_conformers)
        metadata["notes"] = lig["notes"]
        manifest[lig_name] = metadata

    args.manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nDone! Ligand files ready for ODesign. Manifest: {args.manifest}")


if __name__ == "__main__":
    main()
