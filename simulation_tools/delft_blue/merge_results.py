import argparse
import csv
from collections import defaultdict
from pathlib import Path

import pandas as pd

SIMULATION_PREFIX = "sim_no_"
MAX_RESULTS_DIR = "max_results"
MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results"
STACKED_MAX_RESULTS_DIR = "max_results_all"
STACKED_MAX_CONCOMITANT_RESULTS_DIR = "max_concomitant_results_all"

CASE_REL_PATHS = {
    1: "Cancun (hurricane cat 3)/With FVDs/Hard rock/Wind (B = 44 m)/Across-wind vibrations",
    2: "Cancun (hurricane cat 3)/With FVDs/Hard rock/Wind (B = 44 m)/Along-wind vibrations",
    3: "Cancun (hurricane cat 3)/With FVDs/Hard rock/Wind (B = 22 m)/Across-wind vibrations",
    4: "Cancun (hurricane cat 3)/With FVDs/Hard rock/Wind (B = 22 m)/Along-wind vibrations",
    5: "Cancun (hurricane cat 3)/With FVDs/Soft soil/Wind (B = 44 m)/Across-wind vibrations",
    6: "Cancun (hurricane cat 3)/With FVDs/Soft soil/Wind (B = 44 m)/Along-wind vibrations",
    7: "Cancun (hurricane cat 3)/With FVDs/Soft soil/Wind (B = 22 m)/Across-wind vibrations",
    8: "Cancun (hurricane cat 3)/With FVDs/Soft soil/Wind (B = 22 m)/Along-wind vibrations",
    9: "Cancun (hurricane cat 3)/Without FVDs/Hard rock/Wind (B = 44 m)/Across-wind vibrations",
    10: "Cancun (hurricane cat 3)/Without FVDs/Hard rock/Wind (B = 44 m)/Along-wind vibrations",
    11: "Cancun (hurricane cat 3)/Without FVDs/Hard rock/Wind (B = 22 m)/Across-wind vibrations",
    12: "Cancun (hurricane cat 3)/Without FVDs/Hard rock/Wind (B = 22 m)/Along-wind vibrations",
    13: "Cancun (hurricane cat 3)/Without FVDs/Soft soil/Wind (B = 44 m)/Across-wind vibrations",
    14: "Cancun (hurricane cat 3)/Without FVDs/Soft soil/Wind (B = 44 m)/Along-wind vibrations",
    15: "Cancun (hurricane cat 3)/Without FVDs/Soft soil/Wind (B = 22 m)/Across-wind vibrations",
    16: "Cancun (hurricane cat 3)/Without FVDs/Soft soil/Wind (B = 22 m)/Along-wind vibrations",
    17: "Huixquilucan (extra tropical wind)/With FVDs/Hard rock/Wind (B = 44 m)/Across-wind vibrations",
    18: "Huixquilucan (extra tropical wind)/With FVDs/Hard rock/Wind (B = 44 m)/Along-wind vibrations",
    19: "Huixquilucan (extra tropical wind)/With FVDs/Hard rock/Wind (B = 22 m)/Across-wind vibrations",
    20: "Huixquilucan (extra tropical wind)/With FVDs/Hard rock/Wind (B = 22 m)/Along-wind vibrations",
    21: "Huixquilucan (extra tropical wind)/With FVDs/Soft soil/Wind (B = 44 m)/Across-wind vibrations",
    22: "Huixquilucan (extra tropical wind)/With FVDs/Soft soil/Wind (B = 44 m)/Along-wind vibrations",
    23: "Huixquilucan (extra tropical wind)/With FVDs/Soft soil/Wind (B = 22 m)/Across-wind vibrations",
    24: "Huixquilucan (extra tropical wind)/With FVDs/Soft soil/Wind (B = 22 m)/Along-wind vibrations",
    25: "Huixquilucan (extra tropical wind)/Without FVDs/Hard rock/Wind (B = 44 m)/Across-wind vibrations",
    26: "Huixquilucan (extra tropical wind)/Without FVDs/Hard rock/Wind (B = 44 m)/Along-wind vibrations",
    27: "Huixquilucan (extra tropical wind)/Without FVDs/Hard rock/Wind (B = 22 m)/Across-wind vibrations",
    28: "Huixquilucan (extra tropical wind)/Without FVDs/Hard rock/Wind (B = 22 m)/Along-wind vibrations",
    29: "Huixquilucan (extra tropical wind)/Without FVDs/Soft soil/Wind (B = 44 m)/Across-wind vibrations",
    30: "Huixquilucan (extra tropical wind)/Without FVDs/Soft soil/Wind (B = 44 m)/Along-wind vibrations",
    31: "Huixquilucan (extra tropical wind)/Without FVDs/Soft soil/Wind (B = 22 m)/Across-wind vibrations",
    32: "Huixquilucan (extra tropical wind)/Without FVDs/Soft soil/Wind (B = 22 m)/Along-wind vibrations",
}


def simulation_sort_key(path):
    suffix = path.name.replace(SIMULATION_PREFIX, "", 1)
    try:
        return int(suffix), path.name
    except ValueError:
        return 10**9, path.name


def read_csv_rows(csv_path):
    with csv_path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


def stack_result_type(simulation_dirs, source_dir_name, destination_dir_name, output_case_path):
    output_root = output_case_path / destination_dir_name
    output_root.mkdir(parents=True, exist_ok=True)

    files_by_name = defaultdict(list)

    for simulation_dir in simulation_dirs:
        source_dir = simulation_dir / source_dir_name
        if not source_dir.is_dir():
            continue
        for csv_path in sorted(source_dir.glob("*.csv")):
            files_by_name[csv_path.name].append((simulation_dir.name, csv_path))

    written_files = 0
    for file_name, sources in sorted(files_by_name.items()):
        rows_to_write = []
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


def aggregate_results(input_case_path, output_case_path):
    simulation_dirs = sorted(
        [d for d in input_case_path.iterdir() if d.is_dir() and d.name.startswith(SIMULATION_PREFIX)],
        key=simulation_sort_key,
    )

    if not simulation_dirs:
        raise SystemExit("No simulation folders found in {}".format(input_case_path))

    max_results_count = stack_result_type(
        simulation_dirs, MAX_RESULTS_DIR, STACKED_MAX_RESULTS_DIR, output_case_path
    )
    max_concomitant_count = stack_result_type(
        simulation_dirs, MAX_CONCOMITANT_RESULTS_DIR, STACKED_MAX_CONCOMITANT_RESULTS_DIR, output_case_path
    )

    return len(simulation_dirs), max_results_count, max_concomitant_count


def prepare_data(results_folder, output_name):
    output_path = results_folder / output_name
    csv_files = sorted([f for f in results_folder.glob("*.csv") if f.name != output_name])

    if not csv_files:
        return output_path if output_path.exists() else None

    merged = None
    for file in csv_files:
        df = pd.read_csv(file, header=None).iloc[:, :3].copy()
        df.columns = ["simulation", "mp", file.stem]

        if len(df) > 0:
            first_col = str(df.iloc[0, 0]).strip().lower()
            second_col = str(df.iloc[0, 1]).strip().lower()
            if first_col == "simulation" or second_col == "mp":
                df = df.iloc[1:].reset_index(drop=True)

        merged = df if merged is None else merged.merge(df, on=["simulation", "mp"], how="outer")

    merged.to_csv(output_path, index=False)

    for file in csv_files:
        file.unlink()

    return output_path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case-index", type=int, required=True)
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    if args.case_index not in CASE_REL_PATHS:
        raise SystemExit("Unknown case index: {}".format(args.case_index))

    rel_case_path = Path(CASE_REL_PATHS[args.case_index])

    input_case_path = args.input_root / rel_case_path
    output_case_path = args.output_root / "case_{}".format(args.case_index)
    output_case_path.mkdir(parents=True, exist_ok=True)

    simulation_count, _, _ = aggregate_results(input_case_path, output_case_path)
    print("Stacked {} simulations for case {}.".format(simulation_count, args.case_index))

    prepare_data(output_case_path / STACKED_MAX_RESULTS_DIR, "max_results_all.csv")

    print("Final results saved in: {}".format(output_case_path))


if __name__ == "__main__":
    main()