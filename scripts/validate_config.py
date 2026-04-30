#!/usr/bin/env python3
"""Validate ODesign JSON configs used in this project."""

from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import dataclass
from pathlib import Path

try:
    from rdkit import Chem
except ImportError as exc:  # pragma: no cover - environment-dependent
    raise SystemExit(
        "RDKit is required for config validation. Activate the protein-design environment first."
    ) from exc


PROJECT_ROOT = Path(__file__).resolve().parent.parent
CANONICAL_GABA = Chem.MolToSmiles(Chem.MolFromSmiles("[NH3+]CCCC(=O)[O-]"))
CHAIN_TYPES = {"proteinChain", "dnaChain", "rnaChain", "ligand"}
CENTER_METHODS = {"", "global_center", "hotspot_center", "usr_provide_center"}
PDB_RE = re.compile(r"^(?P<chain>[A-Za-z0-9]+)/(?P<start>\d+)(?:-(?P<end>\d+))?$")


@dataclass
class ValidationMessage:
    level: str
    message: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Validate an ODesign config file")
    parser.add_argument("config", type=Path, help="Path to the config JSON file")
    return parser.parse_args()


def resolve_project_path(path_value: str) -> Path:
    path = Path(path_value)
    return path if path.is_absolute() else PROJECT_ROOT / path


def load_json(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)
    if not isinstance(payload, list) or not payload:
        raise ValueError("Config root must be a non-empty JSON list of samples")
    for idx, sample in enumerate(payload, start=1):
        if not isinstance(sample, dict):
            raise ValueError(f"Sample #{idx} is not a JSON object")
    return payload


def canonicalize_smiles(smiles: str) -> str:
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    return Chem.MolToSmiles(molecule)


def parse_pdb_index(path: Path) -> tuple[dict[str, set[int]], dict[tuple[str, int], set[str]]]:
    residues: dict[str, set[int]] = {}
    atoms: dict[tuple[str, int], set[str]] = {}
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            chain = line[21].strip() or "_"
            try:
                resid = int(line[22:26].strip())
            except ValueError:
                continue
            atom_name = line[12:16].strip()
            residues.setdefault(chain, set()).add(resid)
            atoms.setdefault((chain, resid), set()).add(atom_name)
    return residues, atoms


def validate_range_token(token: str, residues: dict[str, set[int]] | None) -> None:
    match = PDB_RE.match(token)
    if match is None:
        return
    chain = match.group("chain")
    start = int(match.group("start"))
    end = int(match.group("end") or start)
    if start > end:
        raise ValueError(f"Invalid residue range: {token}")
    if residues is None:
        return
    if chain not in residues:
        raise ValueError(f"Chain {chain!r} referenced by {token} is absent from ref_file")
    missing = [resid for resid in range(start, end + 1) if resid not in residues[chain]]
    if missing:
        raise ValueError(f"Residues {missing[:5]} referenced by {token} are absent from ref_file")


def validate_sequence(sequence: str, residues: dict[str, set[int]] | None) -> None:
    if not sequence:
        raise ValueError("Empty sequence field")
    for token in sequence.split(","):
        token = token.strip()
        if not token:
            raise ValueError("Empty token in sequence field")
        if "/" in token:
            validate_range_token(token, residues)
            continue
        bounds = token.split("-")
        if len(bounds) != 2:
            raise ValueError(f"Invalid free-design segment: {token}")
        low, high = (int(value) for value in bounds)
        if low < 1 or high < low:
            raise ValueError(f"Invalid free-design range: {token}")


def validate_hotspot(hotspot: str, residues: dict[str, set[int]] | None) -> None:
    if not hotspot:
        raise ValueError("hotspot_center requires a non-empty hotspot field")
    for token in hotspot.split(","):
        validate_range_token(token.strip(), residues)


def validate_condition_atom(
    condition_atom: dict[str, list[str]],
    residues: dict[str, set[int]] | None,
    atoms: dict[tuple[str, int], set[str]] | None,
) -> None:
    for key, atom_names in condition_atom.items():
        if not isinstance(atom_names, list) or not atom_names:
            raise ValueError(f"condition_atom entry {key!r} must be a non-empty list")
        validate_range_token(key, residues)
        if atoms is None:
            continue
        match = PDB_RE.match(key)
        assert match is not None
        chain = match.group("chain")
        resid = int(match.group("start"))
        known_atoms = atoms.get((chain, resid), set())
        unknown_atoms = sorted(set(atom_names) - known_atoms)
        if unknown_atoms:
            raise ValueError(f"condition_atom {key!r} references unknown atoms: {unknown_atoms}")


def validate_sample(sample: dict, config_path: Path) -> list[ValidationMessage]:
    messages: list[ValidationMessage] = []
    name = sample.get("name")
    if not isinstance(name, str) or not name:
        raise ValueError("Every sample requires a non-empty name")

    center_method = sample.get("center_method", "")
    if center_method not in CENTER_METHODS:
        raise ValueError(f"{name}: unsupported center_method {center_method!r}")

    ref_path_value = sample.get("ref_file")
    residues = None
    atoms = None
    if ref_path_value is not None:
        if not isinstance(ref_path_value, str) or not ref_path_value:
            raise ValueError(f"{name}: ref_file must be a non-empty string")
        resolved_ref = resolve_project_path(ref_path_value)
        if not resolved_ref.exists():
            raise ValueError(f"{name}: ref_file does not exist: {resolved_ref}")
        if resolved_ref.suffix.lower() == ".pdb":
            residues, atoms = parse_pdb_index(resolved_ref)
        else:
            messages.append(
                ValidationMessage(
                    "warning",
                    f"{name}: residue-level validation skipped for non-PDB ref_file {resolved_ref.name}",
                )
            )

    if center_method == "hotspot_center":
        validate_hotspot(sample.get("hotspot", ""), residues)

    if "hotspot" in sample and sample.get("hotspot"):
        validate_hotspot(sample["hotspot"], residues)

    if "partial_diff" in sample and sample.get("partial_diff"):
        validate_hotspot(sample["partial_diff"], residues)

    if "condition_atom" in sample:
        condition_atom = sample["condition_atom"]
        if not isinstance(condition_atom, dict):
            raise ValueError(f"{name}: condition_atom must be a JSON object")
        validate_condition_atom(condition_atom, residues, atoms)

    chains = sample.get("chains")
    if not isinstance(chains, list) or not chains:
        raise ValueError(f"{name}: chains must be a non-empty list")

    gaba_seen = False
    for idx, chain in enumerate(chains, start=1):
        if not isinstance(chain, dict):
            raise ValueError(f"{name}: chain #{idx} is not an object")
        chain_type = chain.get("chain_type")
        if chain_type not in CHAIN_TYPES:
            raise ValueError(f"{name}: unsupported chain_type {chain_type!r}")
        sequence = chain.get("sequence")
        smiles = chain.get("smiles")
        if chain_type == "ligand":
            if smiles is None:
                raise ValueError(f"{name}: ligand chain #{idx} requires a smiles field")
            canonical_smiles = canonicalize_smiles(smiles)
            if "gaba" in name.lower():
                gaba_seen = True
                if canonical_smiles != CANONICAL_GABA:
                    raise ValueError(
                        f"{name}: GABA ligand must use zwitterionic SMILES [NH3+]CCCC(=O)[O-]"
                    )
        else:
            if sequence is None:
                raise ValueError(f"{name}: chain #{idx} requires a sequence field")
            if not isinstance(sequence, str):
                raise ValueError(f"{name}: chain #{idx} sequence must be a string")
            validate_sequence(sequence, residues)
            length = chain.get("length")
            if length is not None and (not isinstance(length, int) or length < 1):
                raise ValueError(f"{name}: chain #{idx} length must be a positive integer")

    config_stem = config_path.stem.lower()
    expects_explicit_gaba_ligand = "ligand_binding" in config_stem and not sample.get("motif_scaffolding", False)
    if expects_explicit_gaba_ligand and not gaba_seen:
        messages.append(
            ValidationMessage(
                "warning",
                f"{name}: ligand-binding config has no explicit GABA ligand chain",
            )
        )
    return messages


def main() -> int:
    args = parse_args()
    config_path = args.config.resolve()
    messages: list[ValidationMessage] = []
    try:
        payload = load_json(config_path)
        for sample in payload:
            messages.extend(validate_sample(sample, config_path))
    except Exception as exc:  # pragma: no cover - CLI path
        print(f"ERROR: {exc}")
        return 1

    for message in messages:
        print(f"{message.level.upper()}: {message.message}")
    print(f"OK: {config_path} passed validation with {len(messages)} warning(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
