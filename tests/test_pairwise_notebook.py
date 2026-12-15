"""Synthetic integration test for the new four-table schema and pair-local plots."""
import json, tempfile, os, sys, subprocess
from pathlib import Path
from zipfile import ZipFile
os.environ["MPLBACKEND"]="Agg"
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"script")]
from pairwise_design import read_design
from pairwise_aggregate import aggregate
subprocess.check_call([sys.executable, str(ROOT/"script/sync_notebook.py"), "--check"])
nb=json.loads((ROOT/"notebooks/RNA_pairwise_GO_KEGG.ipynb").read_text())
samples,pairs,collections=read_design(ROOT/"samples.pairwise.example.tsv")
ns={}
rng=np.random.default_rng(2)
with tempfile.TemporaryDirectory() as td:
    td=Path(td)
    genes=[f"G{i:03}" for i in range(100)]
    for i,(k,p) in enumerate(pairs.items()):
        df=pd.DataFrame({"GeneID":[f"ENSG{j:011}.1" for j in range(100)],
                         "ENSEMBL":[f"ENSG{j:011}" for j in range(100)],"SYMBOL":genes})
        df["filter_pass"]=True
        df["baseMean"]=100.
        df["log2FoldChange"]=.1
        df["lfcSE"]=1.
        df["stat"]=.2
        df["pvalue"]=.5
        df["padj"]=.6
        df["log2FoldChange_shrunk"]=.08
        df["lfcSE_shrunk"]=.9
        df["status"]="NS"
        if i==0:
            for a,b,v,status in [(0,14,2.0,"Up"),(15,29,-2.0,"Down")]:
                df.loc[a:b,["log2FoldChange","log2FoldChange_shrunk"]]=v
                df.loc[a:b,"padj"]=.001
                df.loc[a:b,"status"]=status
        for s in p["samples"]: df["norm_"+s]=rng.uniform(1,100,len(df))
        df.loc[99,"filter_pass"]=False
        df.loc[99,"status"]="Filtered"
        df.loc[99,[x for x in df if x not in ("GeneID","ENSEMBL","SYMBOL","filter_pass","status")]]=np.nan
        df.to_csv(td/f"{k}.csv",index=False)
    for c,ks in collections.items():
        aggregate([td/f"{k}.csv" for k in ks],ks,td/f"{c}.csv")
    for i,cell in enumerate(nb["cells"]):
        if cell["cell_type"]!="code": continue
        src="".join(cell["source"]).replace("ROOT = Path('/content')",f"ROOT = Path({str(td)!r})")
        exec(compile(src,f"cell{i}","exec"),ns)
        if "CACHE.mkdir(" in src:
            for name in ns["LIBRARIES"].values():
                (ns["CACHE"]/f"{name}.gmt").write_text("UP\tna\t"+"\t".join(genes[:15])+"\nDOWN\tna\t"+"\t".join(genes[15:30])+"\nOTHER\tna\t"+"\t".join(genes[30:])+"\n")
    assert list(ns["DESIGN"]["Caki"]) == [key for key, pair in pairs.items() if pair["cohort"] == "Caki"]
    assert len(ns["summary"])==19
    assert len(ns["enrichment_summary"])==152
    assert sum(ns["summary"].Up)==15
    with ZipFile(ns["archive"]) as z:
        names=z.namelist()
        assert all(f"{c}.xlsx" in names and f"{c}.csv" in names for c in collections)
        cols=pd.read_csv(ns["OUT"]/"all_Caki.csv",nrows=0).columns.tolist()
        assert cols[:2]==["ENSEMBL","SYMBOL"] and len(cols)==2+95+90  # 95 sample/contrast combinations, 90 metrics
        assert not any("status" in c or "filter_pass" in c for c in cols)
        assert sum(x.endswith("_GO_KEGG.xlsx") for x in names)==19
        assert sum(x.endswith("_PCA.png") for x in names)==19
    print("PASS: 4 XLSX, 19 pair-specific QC and DE analyses, 152 ORA slots; duplicate DKO not retested")
