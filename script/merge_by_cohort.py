import pandas as pd

frames = []
for comp in snakemake.params.comps:
    path = snakemake.input[snakemake.params.comps.index(comp)]
    df = pd.read_csv(path, usecols=["ensembl_id", "log2FoldChange", "padj"])
    df = df.rename(columns={
        "log2FoldChange": f"{comp}_log2FoldChange",
        "padj":           f"{comp}_padj",
    })
    frames.append(df.set_index("ensembl_id"))

merged = pd.concat(frames, axis=1).reset_index()
merged.to_csv(snakemake.output[0], sep="\t", index=False)