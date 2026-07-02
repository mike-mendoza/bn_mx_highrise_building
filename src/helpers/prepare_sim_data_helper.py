import csv
import shutil
import pandas as pd

from collections import defaultdict
from pathlib import Path


SIMULATION_PREFIX = "sim_no_"
MAX_RESULTS_DIR = "max_results"
MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results"
OUTPUT_ROOT_DIR = "results"
STACKED_MAX_RESULTS_DIR = "max_results_all"
STACKED_MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results_all"


def simulation_sort_key(path: Path) -> tuple[int, str]:
    suffix = path.name.removeprefix(SIMULATION_PREFIX)
    try:
        return int(suffix), path.name
    except ValueError:
        return 10**9, path.name


def read_csv_rows(csv_path: Path) -> list[list[str]]:
    with csv_path.open(newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


def stack_result_type(
    simulation_dirs: list[Path],
    source_dir_name: str,
    destination_dir_name: str,
    data_case_path: Path,
) -> int:
    output_root = data_case_path / OUTPUT_ROOT_DIR / destination_dir_name
    output_root.mkdir(parents=True, exist_ok=True)

    files_by_name: dict[str, list[tuple[str, Path]]] = defaultdict(list)

    for simulation_dir in simulation_dirs:
        source_dir = simulation_dir / source_dir_name
        if not source_dir.is_dir():
            continue
        for csv_path in sorted(source_dir.glob("*.csv")):
            files_by_name[csv_path.name].append((simulation_dir.name, csv_path))

    written_files = 0
    for file_name, sources in sorted(files_by_name.items()):
        rows_to_write: list[list[str]] = []
        header_written = False

        for simulation_name, source_path in sources:
            rows = read_csv_rows(source_path)
            if not rows:
                continue

            first_row = rows[0]
            has_header = any(cell.strip() for cell in first_row) and any(
                char.isalpha() for cell in first_row for char in cell
            )

            if has_header:
                if not header_written:
                    rows_to_write.append(["simulation"] + first_row)
                    header_written = True
                data_rows = rows[1:]
            else:
                data_rows = rows

            for row in data_rows:
                rows_to_write.append([simulation_name] + row)

        if rows_to_write:
            output_path = output_root / file_name
            with output_path.open("w", newline="", encoding="utf-8") as handle:
                csv.writer(handle).writerows(rows_to_write)
            written_files += 1

    return written_files


def aggregate_results(data_case_path: Path) -> tuple[int, int, int]:
    simulation_dirs = sorted(
        (
            d
            for d in data_case_path.iterdir()
            if d.is_dir() and d.name.startswith(SIMULATION_PREFIX)
        ),
        key=simulation_sort_key,
    )

    if not simulation_dirs:
        raise SystemExit(f"No simulation folders found in {data_case_path}")

    max_results_count = stack_result_type(
        simulation_dirs, MAX_RESULTS_DIR, STACKED_MAX_RESULTS_DIR, data_case_path
    )
    max_concomitant_count = stack_result_type(
        simulation_dirs,
        MAX_CONCOMITANT_RESULTS_DIR,
        STACKED_MAX_CONCOMITANT_RESULTS_DIR,
        data_case_path,
    )
    return len(simulation_dirs), max_results_count, max_concomitant_count


def prepare_data(results_folder: Path, output_name: str) -> Path | None:
    output_path = results_folder / output_name
    csv_files = sorted(f for f in results_folder.glob("*.csv") if f.name != output_name)

    if not csv_files:
        return output_path if output_path.exists() else None

    merged = None
    for file in csv_files:
        df = pd.read_csv(file).iloc[:, :3].copy()
        df.columns = ["simulation", "mp", file.stem]
        merged = df if merged is None else merged.merge(df, on=["simulation", "mp"], how="outer")

    merged.to_csv(output_path, index=False)

    for file in csv_files:
        file.unlink()

    return output_path


def delete_simulation_folders(data_case_path: Path) -> None:
    for folder in data_case_path.iterdir():
        if folder.is_dir() and folder.name.startswith(SIMULATION_PREFIX):
            shutil.rmtree(folder)

