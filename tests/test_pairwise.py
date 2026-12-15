import csv
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"script")]
from pairwise_design import read_design,DESIGN
from pairwise_count_matrix import combine
from pairwise_aggregate import aggregate
from pairwise_excel import export_report, export_excel

with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp)
    samples,pairs,collections=read_design(ROOT/"samples.pairwise.example.tsv",[tmp],"bulk")
    assert len(samples)==34 and len(pairs)==19
    assert {k:len(v) for k,v in collections.items()}=={"all_HEK_2016":3,"all_HEK_2025":1,"all_Caki":15,"Caki_DKO_vs_TRIM_KO":1}
    assert collections["Caki_DKO_vs_TRIM_KO"]==["Caki_DKO_vs_TRIM28_KO"]
    assert sum(p["cross_year"] for p in pairs.values())==11  # 2+3+1 groups across 3 years: 6+2+3
    assert "Caki_Kaiso_KO_1" not in samples
    for p in pairs.values():
        assert set(p["control_samples"]).isdisjoint(p["treatment_samples"])
        assert len(p["samples"]) in (6,7)
        assert {samples[s]["cohort"] for s in p["samples"]}=={p["cohort"]}
    assert samples["Caki_E535_Cl33"]["fastq"]=="bulk/E535_Cl33.fastq.gz"
    assert {r["year"] for r in samples.values() if r["cohort"]=="Caki" and r["condition"]=="Kaiso_KO"}=={"2019"}
    (tmp/"Caki_WT_1.counts").write_text("g2\t20\ng1\t10\n__no_feature\t3\n")
    assert read_design(ROOT/"samples.pairwise.example.tsv",[tmp],"bulk",True)[0]["Caki_WT_1"]["existing_count"]
    assert not read_design(ROOT/"samples.pairwise.example.tsv",[tmp],"bulk",False)[0]["Caki_WT_1"]["existing_count"]
    (tmp/"other.counts").write_text("g1\t30\ng2\t40\n")
    combine([tmp/"Caki_WT_1.counts",tmp/"other.counts"],["a","b"],tmp/"matrix.tsv")
    assert (tmp/"matrix.tsv").read_text()=="GeneID\ta\tb\ng1\t10\t30\ng2\t20\t40\n"
    for i in (1,2):
        (tmp/f"p{i}.csv").write_text(f"GeneID,ENSEMBL,SYMBOL,filter_pass,padj,status,norm_a\ng1,e1,S1,TRUE,0.001,Up,{i*10}\ng2,e2,S2,FALSE,,Filtered,\n")
    aggregate([tmp/"p1.csv",tmp/"p2.csv"],["p1","p2"],tmp/"wide.csv")
    with (tmp/"wide.csv").open() as f: rows=list(csv.DictReader(f))
    assert rows[0]["p1__norm_a"]=="10" and rows[0]["p2__norm_a"]=="20"
    assert rows[1]["p1__norm_a"]=="" and rows[1]["p1__status"]=="Filtered"
    strict_header=["GeneID","ENSEMBL","SYMBOL"]+["Caki_DKO_vs_WT__"+x for x in ["filter_pass","status","baseMean","log2FoldChange","log2FoldChange_shrunk","lfcSE_shrunk","stat","pvalue","padj","norm_Caki_WT_1"]]
    with (tmp/"strict.csv").open("w",newline="") as f:
        csv.writer(f).writerows([strict_header,["g1","e1","S1","TRUE","Up","100","3","2","0.2","4","0.0001","0.001","10"]])
    export_report(tmp/"strict.csv",tmp/"report.csv")
    with (tmp/"report.csv").open() as f:
        report=list(csv.reader(f))
    assert report[0]==["ENSEMBL","SYMBOL","WT_1__dko_vs_wt","baseMean_dko_vs_wt","log2FoldChange_dko_vs_wt","lfcSE_dko_vs_wt","stat_dko_vs_wt","pvalue_dko_vs_wt","padj_dko_vs_wt"]
    assert report[1]==["e1","S1","10","100","2","0.2","4","0.0001","0.001"]
    export_excel(tmp/"report.csv",tmp/"wide.xlsx")
    with ZipFile(tmp/"wide.xlsx") as z:
        assert "xl/worksheets/sheet1.xml" in z.namelist()
        assert 'patternType="solid"' not in z.read("xl/styles.xml").decode()
    bad=tmp/"bad.tsv"; bad.write_text((ROOT/"samples.pairwise.example.tsv").read_text().replace("Caki_KaisoKO_2.fastq.gz","Caki_KaisoKO_1.fastq.gz"))
    try: read_design(bad)
    except ValueError: pass
    else: raise AssertionError("Bad replicate accepted")
    old_wide = (tmp/"wide.csv").read_bytes()
    # A legacy display column is ignored, even when it contains repeated labels.
    with (ROOT/"samples.pairwise.example.tsv").open() as f:
        manifest = list(csv.DictReader(f, delimiter="\t"))
    with (tmp/"legacy.tsv").open("w", newline="") as f:
        writer=csv.DictWriter(f, fieldnames=list(manifest[0])+["display"], delimiter="\t")
        writer.writeheader()
        writer.writerows([{**row, "display": "same"} for row in manifest])
    assert list(read_design(tmp/"legacy.tsv")[1]) == list(pairs)

    (tmp/"p2.csv").write_text((tmp/"p2.csv").read_text().replace("g2,e2,S2","g3,e3,S3"))
    try: aggregate([tmp/"p1.csv",tmp/"p2.csv"],["p1","p2"],tmp/"bad.csv")
    except ValueError: pass
    else: raise AssertionError("Mismatched genes accepted")
    assert not (tmp/"bad.csv").exists()
    try: aggregate([tmp/"p1.csv",tmp/"p2.csv"],["p1","p2"],tmp/"wide.csv")
    except ValueError: pass
    else: raise AssertionError("Mismatched genes accepted")
    assert (tmp/"wide.csv").read_bytes() == old_wide
    (tmp/"p2.csv").write_text("GeneID,ENSEMBL,SYMBOL,filter_pass,padj,status,norm_a\ng1,e1,S1,TRUE,0.001,Up,20,extra\n")
    try: aggregate([tmp/"p1.csv",tmp/"p2.csv"],["p1","p2"],tmp/"bad.csv")
    except ValueError as e: assert "row 2" in str(e) and "p2.csv" in str(e)
    else: raise AssertionError("Malformed CSV row accepted")
    assert not (tmp/"bad.csv").exists()
print("PASS: 34 samples, 19 independent pairs, years, exclusions, count reuse, pair-qualified aggregation and Excel")
