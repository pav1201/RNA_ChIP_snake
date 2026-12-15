"""Experimental groups and independent, ordered pairwise contrasts."""
import csv
import re
from itertools import combinations
from pathlib import Path

# Group order defines the denominator/numerator; do not sort alphabetically.
DESIGN = {
    "HEK_2016": {"WT": (3, 2016), "K42R": (3, 2016), "Kaiso_KO": (3, 2016)},
    "HEK_2025": {"WT": (3, 2025), "Trim_KO": (3, 2025)},
    "Caki": {
        "WT": (3, 2019), "Trim_KO": (3, 2023), "DKO": (3, 2023),
        "E535": (3, 2021), "K42R": (4, 2023), "Kaiso_KO": (3, 2019),
    },
}
NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def condition_label(condition):
    return "TRIM28_KO" if condition == "Trim_KO" else condition


def read_design(path, count_dirs=(), bulk_dir="data/bulk", reuse=False):
    groups = {cohort: {condition: [] for condition in spec}
              for cohort, spec in DESIGN.items()}
    samples, used = {}, set()
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"cohort", "cell_line", "condition", "year",
                    "sample", "fastq", "reuse_count_id"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing sample sheet columns: {sorted(missing)}")

        for row in reader:
            row = {key: (value or "").strip() for key, value in row.items()}
            cohort, condition, sample = row["cohort"], row["condition"], row["sample"]
            if cohort not in DESIGN or condition not in DESIGN[cohort]:
                raise ValueError(f"Unknown cohort/condition {cohort}/{condition}")
            if row["year"] != str(DESIGN[cohort][condition][1]):
                raise ValueError(f"Incorrect year for {sample}")
            cell_line = "Caki-1" if cohort == "Caki" else "HEK293"
            if row["cell_line"] != cell_line:
                raise ValueError(f"Incorrect cell line: {sample}")
            if not NAME.fullmatch(sample) or sample in samples:
                raise ValueError(f"Invalid or duplicate sample {sample}")

            fastq = row["fastq"].replace("{bulk}", str(bulk_dir))
            if not fastq.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
                raise ValueError(f"Invalid FASTQ: {fastq}")
            if cohort == "Caki" and condition == "Kaiso_KO":
                if sample.endswith("_1") or Path(fastq).name == "Caki_KaisoKO_1.fastq.gz":
                    raise ValueError("Excluded low-quality Caki Kaiso KO replicate 1")

            reuse_id = row["reuse_count_id"]
            if reuse_id and not NAME.fullmatch(reuse_id):
                raise ValueError(f"Invalid reuse ID {reuse_id}")
            existing = None
            if reuse and reuse_id:
                for directory in count_dirs:
                    candidate = Path(directory) / (reuse_id + ".counts")
                    if candidate.is_file():
                        existing = str(candidate)
                        break

            canonical = Path(fastq).resolve()
            if canonical in used:
                raise ValueError(f"Repeated FASTQ: {fastq}")
            used.add(canonical)
            row.update(fastq=fastq, existing_count=existing)
            samples[sample] = row
            groups[cohort][condition].append(row)

    for cohort, spec in DESIGN.items():
        for condition, (replicates, _) in spec.items():
            if len(groups[cohort][condition]) != replicates:
                raise ValueError(f"{cohort}/{condition}: expected {replicates} samples")

    reused = [Path(row["existing_count"]).resolve()
              for row in samples.values() if row["existing_count"]]
    if len(reused) != len(set(reused)):
        raise ValueError("Same count file reused for different samples")

    pairs = {}
    collections = {f"all_{cohort}": [] for cohort in DESIGN}
    collections["Caki_DKO_vs_TRIM_KO"] = []
    for cohort, conditions in groups.items():
        for control, treatment in combinations(conditions, 2):
            key = f"{cohort}_{condition_label(treatment)}_vs_{condition_label(control)}"
            rows = conditions[control] + conditions[treatment]
            batches = [row.get("batch", "") for row in rows]
            if any(batches) and not all(batches):
                raise ValueError(f"Incomplete optional batch data: {key}")
            pairs[key] = {
                "cohort": cohort, "control": control, "treatment": treatment,
                "samples": [row["sample"] for row in rows],
                "rows": rows,
                "control_samples": [row["sample"] for row in conditions[control]],
                "treatment_samples": [row["sample"] for row in conditions[treatment]],
                "batch": batches if all(batches) else [],
                "cross_year": DESIGN[cohort][control][1] != DESIGN[cohort][treatment][1],
            }
            collections[f"all_{cohort}"].append(key)
            if key == "Caki_DKO_vs_TRIM28_KO":
                collections["Caki_DKO_vs_TRIM_KO"].append(key)
    return samples, pairs, collections
