"""List, for every catalog table, which tools have filled it in a set of datasets.

The project admits a table to the catalog on real output of one tool and treats it as
provisional until a second, independent tool fills it. This script measures where each
table stands.

Usage: table_evidence.py <dataset folder> [<dataset folder> ...]
Simulators and the project's own steps are listed apart from analysis tools.
"""

import sys
from pathlib import Path

import duckdb

from capsomer.bundle import literal
from capsomer.schema import load_catalog

NOT_ANALYSIS_TOOLS = (
    "viroforge",
    "cut_pieces",
    "capsomer-workflow",
    "none: genomes shipped with CheckM2",
)


def main() -> None:
    catalog = load_catalog()
    tools: dict[str, set[str]] = {name: set() for name in catalog.tables}
    held: dict[str, int] = dict.fromkeys(catalog.tables, 0)
    con = duckdb.connect()
    for folder in map(Path, sys.argv[1:]):
        runs = folder / "run.parquet"
        if not runs.exists():
            continue
        for name in catalog.tables:
            path = folder / f"{name}.parquet"
            if not path.exists():
                continue
            scan = f"read_parquet({literal(str(path))})"
            rows = con.execute(f"SELECT count(*) FROM {scan}").fetchone()
            if not rows or not rows[0]:
                continue
            held[name] += 1
            columns = [str(c[0]) for c in con.execute(f"DESCRIBE SELECT * FROM {scan}").fetchall()]
            if "run_id" in columns:
                found = con.execute(
                    f"SELECT DISTINCT r.tool FROM {scan} x JOIN read_parquet({literal(str(runs))}) r USING (run_id)"
                ).fetchall()
                tools[name].update(str(t[0]) for t in found)
    print("table\tshape\tdatasets_holding_it\tanalysis_tools\tother_sources")
    for name, table in catalog.tables.items():
        real = sorted(t for t in tools[name] if t not in NOT_ANALYSIS_TOOLS)
        other = sorted(t for t in tools[name] if t in NOT_ANALYSIS_TOOLS)
        print(f"{name}\t{table.shape}\t{held[name]}\t{', '.join(real)}\t{', '.join(other)}")


if __name__ == "__main__":
    main()
