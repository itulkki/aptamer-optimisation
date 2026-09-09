#!/usr/bin/env python3
"""Prepare arbitrary protein-RNA complexes and run CoPRA dG inference."""

# Author: GPT 5.6

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import yaml

REQUIRED_INPUT_COLUMNS = (
    "id",
    "pdb_file",
    "protein_chains",
    "rna_chains",
    "protein_sequence",
    "rna_sequence",
)
PREDICTION_COLUMN_NAMES = {
    "pred",
    "prediction",
    "predictions",
    "dg_pred",
    "y_hat",
}


@dataclass(frozen=True)
class PredictionPaths:
    """Resolved locations used during one prediction run."""

    copra_home: Path
    input_csv: Path
    pdb_directory: Path
    weights_directory: Path
    output_csv: Path
    cache_directory: Path
    working_directory: Path
    prepared_dataset_directory: Path
    prepared_pdb_directory: Path
    upstream_output_directory: Path


def parse_command_line() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run CoPRA binding-affinity predictions from a CSV file.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input-csv", required=True)
    parser.add_argument("--pdb-dir", required=True)
    parser.add_argument("--output-csv", required=True)
    parser.add_argument("--cache-dir", default="./copra_cache")
    parser.add_argument("--work-dir")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--num-workers", type=int, default=2)
    parser.add_argument(
        "--weights-dir",
        default=os.environ.get("COPRA_WEIGHTS", "/opt/CoPRA/weights"),
        help="Normally omitted because weights are embedded in the container.",
    )
    parser.add_argument("--checkpoint-glob", default="CoPRA_fold*.ckpt")
    parser.add_argument("--keep-work", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args()


def resolve_prediction_paths(arguments: argparse.Namespace) -> PredictionPaths:
    copra_home = Path(os.environ.get("COPRA_HOME", "/opt/CoPRA")).resolve()
    if arguments.work_dir:
        working_directory = Path(arguments.work_dir).resolve()
    else:
        working_directory = Path(tempfile.mkdtemp(prefix="copra-inference-"))

    prepared_dataset_directory = working_directory / "dataset"
    return PredictionPaths(
        copra_home=copra_home,
        input_csv=Path(arguments.input_csv).resolve(),
        pdb_directory=Path(arguments.pdb_dir).resolve(),
        weights_directory=Path(arguments.weights_dir).resolve(),
        output_csv=Path(arguments.output_csv).resolve(),
        cache_directory=Path(arguments.cache_dir).resolve(),
        working_directory=working_directory,
        prepared_dataset_directory=prepared_dataset_directory,
        prepared_pdb_directory=prepared_dataset_directory / "PDBs",
        upstream_output_directory=working_directory / "outputs",
    )


def read_and_validate_input(paths: PredictionPaths) -> pd.DataFrame:
    require_existing_path(paths.copra_home, "CoPRA installation")
    require_existing_path(paths.input_csv, "input CSV")
    require_existing_path(paths.pdb_directory, "PDB directory")
    require_existing_path(paths.weights_directory, "weights directory")

    input_rows = pd.read_csv(paths.input_csv, dtype=str).fillna("")
    missing_columns = [
        column for column in REQUIRED_INPUT_COLUMNS if column not in input_rows.columns
    ]
    if missing_columns:
        fail("Input CSV is missing columns: " + ", ".join(missing_columns))
    if input_rows.empty:
        fail("Input CSV contains no rows")
    if input_rows["id"].duplicated().any():
        fail("Values in the 'id' column must be unique")

    for row in input_rows.itertuples(index=False):
        pdb_path = paths.pdb_directory / row.pdb_file
        if not pdb_path.is_file():
            fail(f"PDB file for id '{row.id}' was not found: {pdb_path}")
        if not row.protein_sequence:
            fail(f"Protein sequence is empty for id '{row.id}'")
        if not row.rna_sequence:
            fail(f"RNA sequence is empty for id '{row.id}'")

    return input_rows


def require_existing_path(path: Path, description: str) -> None:
    if not path.exists():
        fail(f"{description} was not found: {path}")


def find_model_checkpoints(
    weights_directory: Path, checkpoint_pattern: str
) -> list[Path]:
    checkpoint_files = sorted(weights_directory.glob(checkpoint_pattern))
    if not checkpoint_files:
        fail(
            f"No checkpoints matching '{checkpoint_pattern}' were found in "
            f"{weights_directory}"
        )
    return checkpoint_files


def create_upstream_dataset(
    input_rows: pd.DataFrame, paths: PredictionPaths, number_of_folds: int
) -> Path:
    paths.prepared_pdb_directory.mkdir(parents=True, exist_ok=True)
    paths.upstream_output_directory.mkdir(parents=True, exist_ok=True)
    paths.cache_directory.mkdir(parents=True, exist_ok=True)

    upstream_rows = []
    for row in input_rows.itertuples(index=False):
        source_pdb = paths.pdb_directory / row.pdb_file
        destination_pdb = paths.prepared_pdb_directory / f"{row.id}.pdb"
        shutil.copy2(source_pdb, destination_pdb)
        upstream_row = {
            "PDB": row.id,
            "Protein chains": row.protein_chains,
            "RNA chains": row.rna_chains,
            "Protein sequences": row.protein_sequence,
            "RNA sequences": row.rna_sequence,
            "△G(kcal/mol)": 0.0,
            "split": "test",
        }

        for fold_index in range(number_of_folds):
            upstream_row[f"fold_{fold_index}"] = "test"

        upstream_rows.append(upstream_row)

    prepared_csv = paths.prepared_dataset_directory / "input.csv"
    pd.DataFrame(upstream_rows).to_csv(prepared_csv, index=False)
    return prepared_csv


def write_upstream_configuration(
    arguments: argparse.Namespace,
    paths: PredictionPaths,
    prepared_csv: Path,
    checkpoint_files: list[Path],
) -> tuple[Path, Path]:
    dataset_configuration = {
        "dataset_type": "structure_dataset",
        "df_path": str(prepared_csv),
        "data_root": str(paths.prepared_pdb_directory),
        "batch_size": arguments.batch_size,
        "num_workers": arguments.num_workers,
        "cache_dir": str(paths.cache_directory),
        "col_prot_chain": "Protein chains",
        "col_na_chain": "RNA chains",
        "col_prot": "Protein sequences",
        "col_na": "RNA sequences",
        "col_label": "△G(kcal/mol)",
        "transform": [
            {
                "type": "select_atom",
                "resolution": "backbone"
            },
            {
                "type": "selected_region_with_distmap",
                "patch_size": 256
            },
            {
                "type": "subtract_center_of_mass",
            },
        ],
        # my (human) fixes
        "loss_type": "regression",
        "strategy": "separate"
    }
    run_configuration = {
        "seed": 42,
        "num_folds": len(checkpoint_files),
        "ckpts": [str(checkpoint) for checkpoint in checkpoint_files],
        "output_dir": str(paths.upstream_output_directory),
        "wandb": False,
        "gpus": [0] # my (human) fix
    }

    dataset_config_path = paths.working_directory / "dataset.yml"
    run_config_path = paths.working_directory / "run.yml"
    write_yaml(dataset_config_path, dataset_configuration)
    write_yaml(run_config_path, run_configuration)
    return dataset_config_path, run_config_path


def write_yaml(output_path: Path, content: dict) -> None:
    output_path.write_text(yaml.safe_dump(content, sort_keys=False))


def build_copra_command(
    paths: PredictionPaths, dataset_config_path: Path, run_config_path: Path
) -> list[str]:
    return [
        sys.executable,
        str(paths.copra_home / "run.py"),
        "test",
        "dG",
        "--model_config",
        str(paths.copra_home / "config/models/copra.yml"),
        "--data_config",
        str(dataset_config_path),
        "--run_config",
        str(run_config_path),
    ]


def run_copra(command: list[str], paths: PredictionPaths) -> None:
    environment = os.environ.copy()
    environment["COPRA_HOME"] = str(paths.copra_home)
    subprocess.run(
        command,
        cwd=paths.copra_home,
        env=environment,
        check=True,
    )


def find_prediction_table(
    output_directory: Path, expected_row_count: int
) -> tuple[Path, pd.DataFrame, str]:
    for candidate_path in sorted(output_directory.rglob("*.csv")):
        try:
            candidate_table = pd.read_csv(candidate_path)
        except Exception:
            continue

        prediction_columns = [
            column
            for column in candidate_table.columns
            if column.lower() in PREDICTION_COLUMN_NAMES
            or "pred" in column.lower()
        ]
        if len(candidate_table) == expected_row_count and prediction_columns:
            return candidate_path, candidate_table, prediction_columns[0]

    fail(
        "CoPRA completed, but no per-sample prediction CSV was found under "
        f"{output_directory}. Keep the working directory and inspect the "
        "upstream outputs. The installed CoPRA revision may need a small "
        "prediction-export callback."
    )


def write_final_predictions(
    input_rows: pd.DataFrame,
    prediction_table: pd.DataFrame,
    prediction_column: str,
    output_csv: Path,
) -> None:
    final_table = input_rows.copy()
    final_table["predicted_dG_kcal_mol"] = pd.to_numeric(
        prediction_table[prediction_column], errors="coerce"
    ).to_numpy()
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    final_table.to_csv(output_csv, index=False)


def clean_temporary_directory(
    paths: PredictionPaths, user_supplied_work_directory: bool, keep_work: bool
) -> None:
    should_remove = not user_supplied_work_directory and not keep_work
    if should_remove:
        shutil.rmtree(paths.working_directory)
    else:
        print(f"Working directory retained: {paths.working_directory}")


def print_command(command: list[str]) -> None:
    print("Running:", " ".join(command), flush=True)


def fail(message: str) -> None:
    raise SystemExit(f"copra-predict: {message}")


def main() -> None:
    arguments = parse_command_line()
    paths = resolve_prediction_paths(arguments)
    input_rows = read_and_validate_input(paths)
    checkpoint_files = find_model_checkpoints(
        paths.weights_directory, arguments.checkpoint_glob
    )
    print(f'checkpoint files:', checkpoint_files)
    prepared_csv = create_upstream_dataset(input_rows, paths, len(checkpoint_files))
    dataset_config_path, run_config_path = write_upstream_configuration(
        arguments, paths, prepared_csv, checkpoint_files
    )
    command = build_copra_command(paths, dataset_config_path, run_config_path)
    print_command(command)

    if arguments.dry_run:
        print(f"Prepared working directory: {paths.working_directory}")
        return

    run_copra(command, paths)
    prediction_file, prediction_table, prediction_column = find_prediction_table(
        paths.upstream_output_directory, len(input_rows)
    )
    write_final_predictions(
        input_rows, prediction_table, prediction_column, paths.output_csv
    )
    print(
        f"Wrote {len(input_rows)} predictions to {paths.output_csv} "
        f"using {prediction_file}"
    )
    clean_temporary_directory(
        paths,
        user_supplied_work_directory=arguments.work_dir is not None,
        keep_work=arguments.keep_work,
    )


if __name__ == "__main__":
    main()
