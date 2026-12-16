import pandas as pd

tables = []

for sample, path in zip(
    snakemake.params.samples,
    snakemake.input
 ):
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False
    )

    df.columns = ["GeneID", sample]

    # Remove HTSeq summary rows
    df = df[~df["GeneID"].str.startswith("__")]

    if df.empty or df["GeneID"].duplicated().any():
        raise ValueError(f"Invalid gene IDs in {path}")

    df[sample] = df[sample].astype("int64")

    if (df[sample] < 0).any():
        raise ValueError(f"Negative counts in {path}")

    tables.append(df.set_index("GeneID"))

matrix = pd.concat(tables, axis=1)

if matrix.isna().any().any():
    raise ValueError("Inconsistent gene IDs between samples")

matrix.to_csv(snakemake.output[0], sep="\t")