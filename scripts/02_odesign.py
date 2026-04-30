#!/usr/bin/env python3
"""Run ODesign with project-specific defaults and validation."""

from __future__ import annotations

import argparse
import json
import platform
import shlex
import shutil
import subprocess
import sys
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent.parent
ODESIGN_ROOT = PROJECT_ROOT / "data" / "foundry-models" / "odesign"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "outputs" / "stage_A_odesign"
DEFAULT_DATA_DIR = ODESIGN_ROOT / "data"
DEFAULT_CKPT_DIR = ODESIGN_ROOT / "ckpt"
DEFAULT_VALIDATOR_PYTHON = next(
    (
        str(path)
        for path in [
            Path.home() / "Downloads" / "anaconda3" / "envs" / "protein-design" / "bin" / "python",
            Path(shutil.which("python") or sys.executable),
        ]
        if path.exists()
    ),
    sys.executable,
)

CONFIG_PRESETS = {
    "gaba_odesign_ligand_binding.json": {
        "exp_name": "gaba_ligand_binding",
        "seeds": "[42, 123, 456, 789, 1011]",
        "n_sample": 500,
        "invfold_topk": 8,
    },
    "gaba_odesign_motif_scaffold.json": {
        "exp_name": "gaba_motif_scaffold",
        "seeds": "[42, 123, 456, 789, 1011]",
        "n_sample": 500,
        "invfold_topk": 8,
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run ODesign for the GABA track")
    parser.add_argument("--input", type=Path, required=True, help="ODesign JSON config file")
    parser.add_argument(
        "--infer-model-name",
        default="odesign_base_prot_flex",
        help="ODesign inference model name",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--data-root-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--ckpt-root-dir", type=Path, default=DEFAULT_CKPT_DIR)
    parser.add_argument("--exp-name", default=None)
    parser.add_argument("--seeds", default=None, help='Seed list string such as "[42, 123]"')
    parser.add_argument("--n-sample", type=int, default=None)
    parser.add_argument("--invfold-topk", type=int, default=None)
    parser.add_argument("--use-msa", action="store_true", default=False)
    parser.add_argument("--num-workers", type=int, default=4)
    parser.add_argument(
        "--python-executable",
        default=sys.executable,
        help="Python executable inside the prepared ODesign environment",
    )
    parser.add_argument(
        "--validator-python-executable",
        default=DEFAULT_VALIDATOR_PYTHON,
        help="Python executable used for config validation with RDKit available",
    )
    parser.add_argument("--dry-run", action="store_true", help="Print the command without running it")
    return parser.parse_args()


def resolve_runtime(args: argparse.Namespace) -> dict[str, str | int | Path]:
    preset = CONFIG_PRESETS.get(args.input.name, {})
    return {
        "exp_name": args.exp_name or preset.get("exp_name") or args.input.stem,
        "seeds": args.seeds or preset.get("seeds") or "[42]",
        "n_sample": args.n_sample or preset.get("n_sample") or 20,
        "invfold_topk": args.invfold_topk or preset.get("invfold_topk") or 8,
    }


def ensure_environment(input_path: Path, data_root_dir: Path, ckpt_root_dir: Path) -> None:
    required_paths = {
        "input config": input_path,
        "ODesign root": ODESIGN_ROOT,
        "ODesign inference entry": ODESIGN_ROOT / "scripts" / "inference.py",
        "data root": data_root_dir,
        "checkpoint root": ckpt_root_dir,
    }
    missing = [f"{label}: {path}" for label, path in required_paths.items() if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing ODesign runtime paths:\n" + "\n".join(missing))

    required_data = [
        data_root_dir / "components.v20240608.cif",
        data_root_dir / "components.v20240608.cif.rdkit_mol.pkl",
        ckpt_root_dir / "odesign_base_prot_flex.pt",
    ]
    absent = [str(path) for path in required_data if not path.exists()]
    if absent:
        raise FileNotFoundError(
            "ODesign runtime is incomplete; missing required data/checkpoints:\n"
            + "\n".join(absent)
        )


def probe_runtime(python_executable: str) -> dict[str, str | bool | None]:
    probe_code = """
import platform
import sys

result = {
    "python_executable": sys.executable,
    "python_version": sys.version.split()[0],
    "platform": platform.platform(),
    "torch_version": None,
    "mps_built": None,
    "mps_available": None,
    "torch_import_error": None,
}
try:
    import torch
    result["torch_version"] = torch.__version__
    result["mps_built"] = bool(torch.backends.mps.is_built())
    result["mps_available"] = bool(torch.backends.mps.is_available())
except Exception as exc:
    result["torch_import_error"] = repr(exc)
print(__import__("json").dumps(result))
""".strip()
    result = subprocess.run(
        [python_executable, "-c", probe_code],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        return {
            "python_executable": python_executable,
            "python_version": None,
            "platform": platform.platform(),
            "torch_version": None,
            "mps_built": None,
            "mps_available": None,
            "torch_import_error": f"Runtime probe failed: {result.stderr.strip() or result.stdout.strip()}",
        }
    return json.loads(result.stdout)


def validate_config(input_path: Path, validator_python_executable: str) -> None:
    validator = PROJECT_ROOT / "scripts" / "validate_config.py"
    result = subprocess.run(
        [validator_python_executable, str(validator), str(input_path)],
        check=False,
    )
    if result.returncode != 0:
        raise RuntimeError(f"Config validation failed for {input_path}")


def build_command(
    args: argparse.Namespace,
    runtime: dict[str, str | int | Path],
    input_path: Path,
) -> list[str]:
    return [
        args.python_executable,
        str(ODESIGN_ROOT / "scripts" / "inference.py"),
        f"exp=train_{args.infer_model_name}",
        f"data_root_dir={args.data_root_dir}",
        f"ckpt_root_dir={args.ckpt_root_dir}",
        f"exp.infer_model_name={args.infer_model_name}",
        "exp.design_modality=protein",
        f"exp.input_json_path={input_path}",
        f"exp.exp_name={runtime['exp_name']}",
        f"exp.seeds={runtime['seeds']}",
        f"exp.model.sample_diffusion.N_sample={runtime['n_sample']}",
        f"exp.use_msa={'true' if args.use_msa else 'false'}",
        f"exp.num_workers={args.num_workers}",
        f"exp.invfold_topk={runtime['invfold_topk']}",
        f"hydra.run.dir={args.output_dir}",
    ]


def write_manifest(
    manifest_path: Path,
    args: argparse.Namespace,
    runtime: dict[str, str | int | Path],
    command: list[str],
    status: str,
    runtime_probe: dict[str, str | bool | None],
) -> None:
    manifest = {
        "status": status,
        "input_config": str(args.input.resolve()),
        "odesign_root": str(ODESIGN_ROOT),
        "data_root_dir": str(Path(args.data_root_dir).resolve()),
        "ckpt_root_dir": str(Path(args.ckpt_root_dir).resolve()),
        "infer_model_name": args.infer_model_name,
        "validator_python_executable": args.validator_python_executable,
        "exp_name": runtime["exp_name"],
        "seeds": runtime["seeds"],
        "n_sample": runtime["n_sample"],
        "invfold_topk": runtime["invfold_topk"],
        "command": command,
        "runtime_probe": runtime_probe,
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    args = parse_args()
    args.input = args.input.resolve()
    args.output_dir = args.output_dir.resolve()
    runtime = resolve_runtime(args)
    manifest_path = args.output_dir / "odesign_manifest.json"

    validate_config(args.input, args.validator_python_executable)
    runtime_probe = probe_runtime(args.python_executable)
    if not args.dry_run:
        ensure_environment(args.input, args.data_root_dir, args.ckpt_root_dir)
    command = build_command(args, runtime, args.input)

    if args.dry_run:
        print("DRY RUN")
        print(" ".join(shlex.quote(part) for part in command))
        write_manifest(manifest_path, args, runtime, command, "dry_run", runtime_probe)
        return 0

    result = subprocess.run(command, cwd=str(ODESIGN_ROOT), check=False)
    write_manifest(
        manifest_path,
        args,
        runtime,
        command,
        "completed" if result.returncode == 0 else "failed",
        runtime_probe,
    )
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
