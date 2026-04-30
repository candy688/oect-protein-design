#!/usr/bin/env python3
"""Run the AlphaFold3 stage through a user-supplied external command template."""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Bridge the AF3 stage to an external service or local adapter command."
    )
    parser.add_argument("--input", type=Path, required=True, help="Input file for the external AF3 stage")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for adapter outputs")
    parser.add_argument(
        "--command-template",
        default=os.environ.get("AF3_SUBMIT_COMMAND"),
        help=(
            "Command template for the external AF3 step. Use {input} and {output_dir} placeholders. "
            "Defaults to AF3_SUBMIT_COMMAND from the environment."
        ),
    )
    parser.add_argument("--dry-run", action="store_true", help="Print the rendered command without executing it")
    return parser.parse_args()


def write_manifest(
    manifest_path: Path,
    input_path: Path,
    output_dir: Path,
    command_template: str | None,
    rendered_command: str | None,
    status: str,
) -> None:
    payload = {
        "status": status,
        "input": str(input_path.resolve()),
        "output_dir": str(output_dir.resolve()),
        "command_template": command_template,
        "rendered_command": rendered_command,
    }
    manifest_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    args = parse_args()
    args.input = args.input.resolve()
    args.output_dir = args.output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = args.output_dir / "af3_adapter_manifest.json"

    rendered_command = None
    if args.command_template:
        rendered_command = args.command_template.format(
            input=str(args.input),
            output_dir=str(args.output_dir),
        )

    if args.dry_run:
        print("DRY RUN")
        if rendered_command:
            print(rendered_command)
        else:
            print("AF3_SUBMIT_COMMAND is not set")
        write_manifest(
            manifest_path,
            args.input,
            args.output_dir,
            args.command_template,
            rendered_command,
            "dry_run",
        )
        return 0

    if not rendered_command:
        raise SystemExit(
            "AF3_SUBMIT_COMMAND or --command-template is required. "
            "Use placeholders {input} and {output_dir} to define the external AF3 call."
        )

    result = subprocess.run(rendered_command, shell=True, check=False)
    write_manifest(
        manifest_path,
        args.input,
        args.output_dir,
        args.command_template,
        rendered_command,
        "completed" if result.returncode == 0 else "failed",
    )
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
