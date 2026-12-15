"""Stream pair-local results into a wide table without transforming values."""
import csv
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path
from tempfile import NamedTemporaryFile

IDS = ["GeneID", "ENSEMBL", "SYMBOL"]


def aggregate(paths, comparisons, out):
    if not paths or len(paths) != len(comparisons) or len(set(comparisons)) != len(comparisons):
        raise ValueError("Invalid comparison inputs")

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # Publish only a complete table; retain any previous output on failure.
    with NamedTemporaryFile(mode="w", newline="", encoding="utf-8",
                            dir=out.parent, delete=False) as temp:
        temp_path = Path(temp.name)
        try:
            with ExitStack() as stack:
                readers = [csv.reader(stack.enter_context(open(p, newline="", encoding="utf-8")))
                           for p in paths]
                headers = [next(reader, []) for reader in readers]
                for path, header in zip(paths, headers):
                    if header[:3] != IDS or len(header) != len(set(header)):
                        raise ValueError(f"{path}: invalid pair table header")

                writer = csv.writer(temp, lineterminator="\n")
                writer.writerow(IDS + [f"{pair}__{field}"
                                       for pair, header in zip(comparisons, headers)
                                       for field in header[3:]])
                previous = None
                for line, rows in enumerate(zip_longest(*readers), 2):
                    for path, row, header in zip(paths, rows, headers):
                        if row is None:
                            raise ValueError(f"{path}: missing row {line}")
                        if len(row) != len(header):
                            raise ValueError(f"{path}: row {line}: expected {len(header)} fields, got {len(row)}")
                        if row[:3] != rows[0][:3]:
                            raise ValueError(f"{path}: row {line}: gene IDs/annotations differ")
                    if previous is not None and rows[0][0] <= previous:
                        raise ValueError(f"Row {line}: gene IDs must be sorted and unique")
                    previous = rows[0][0]
                    writer.writerow(rows[0][:3] + [value for row in rows for value in row[3:]])
            temp.close()
            temp_path.replace(out)
        finally:
            temp_path.unlink(missing_ok=True)


if "snakemake" in globals():
    aggregate(list(snakemake.input.tables), list(snakemake.params.comparisons), snakemake.output[0])
