import pandas as pd

tables = []

for path, comp in zip(
    snakemake.input,
    snakemake.params.comps,
    strict=True
):
    meta = snakemake.params.meta[comp]
    name = f"{meta['treatment_name']}_vs_{meta['control_name']}"

    df = pd.read_csv(
        path,
        usecols=["ensembl_id", "padj", "log2FoldChange"],
        index_col="ensembl_id"
    )

    df = df.rename(columns={
        "padj": f"{name}_padj",
        "log2FoldChange": f"{name}_logFC"
    })

    tables.append(df[[f"{name}_padj", f"{name}_logFC"]])

merged = pd.concat(tables, axis=1)

merged.to_csv(
    snakemake.output[0],
    sep="\t",
    na_rep="NA"
)