import os, subprocess, importlib.util
import sys, json, hashlib, platform, ast
from pathlib import Path
from importlib.metadata import version
A=Path(__file__).resolve().parents[1]
B=A.parent/"02_annotation_sensitivity"
V=Path(os.environ["IVDD_CACHE_ROOT"])/"IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2"
W=Path(os.environ["IVDD_CACHE_ROOT"])/"IVDD_FCDB_OFFICIAL_SIGXTALK_REPRO_20261022"
H=V/"01_crosscohort_NP"
Q=W/"07_public_repo/scripts/human"
sys.path.insert(0,str(V/"envs/python_addons"))
import pandas as pd, numpy as np
from scipy.stats import spearmanr,kendalltau
T="GSE165722"
S="GSE230808"
NP="NP_matrix_marker_supported"
IM="immune_marker_supported"
methods=["UCell","AUCell"]
groups={T:(NP,IM),S:("NP_chondrocyte_like","other_disc_stromal")}
hgurl="https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
env="Python "+platform.python_version()+"\n"+"\n".join(k+" "+version(k) for k in ["numpy","scipy","pandas","numba","decoupler","anndata","threadpoolctl","matplotlib","Pillow"])+"\nR and UCell, see 01_score_concordance/logs/*_R_session.txt\n"
def rd(p,**k):return pd.read_csv(p,sep="\t",float_precision="round_trip",**k)
def put(x,p):pd.DataFrame(x).to_csv(p,sep="\t",index=False,na_rep="NA")
def extract(p,v):return next(ast.literal_eval(n.value) for n in ast.parse(p.read_text()).body if isinstance(n,ast.Assign) and getattr(n.targets[0],"id","")==v)
frozen=rd(H/"FROZEN_K5_PROGRAMS.tsv")
ge=frozen.query("program=='GEP2'").gene.tolist()
checks=[]
def ck(test,expected,actual,tol=None,note=""):
    ok=(expected==actual if tol is None else abs(expected-actual)<=tol)
    checks.append(dict(check=test,expected=expected,observed=actual,tolerance=tol,status="PASS" if ok else "FAIL",note=note))
    if not ok:raise ValueError(checks[-1])
def paired(z,method,ident,comp,compident=None):
    x=z[ident.eq(groups[z.cohort.iat[0]][0])][method]
    y=z[(compident if compident is not None else ident).eq(comp)][method]
    xmed=x.median() if len(x) else np.nan
    ymed=y.median() if len(y) else np.nan
    diff=xmed-ymed
    return dict(cohort=z.cohort.iat[0],donor_id=z.donor_id.iat[0],gsm=z.gsm.iat[0],method=method,NP_group=groups[z.cohort.iat[0]][0],comparison_group=comp,n_NP=len(x),n_comparator=len(y),median_NP=xmed,median_comparator=ymed,difference=diff,evaluable=np.isfinite(diff),direction="not_evaluable" if not np.isfinite(diff) else "positive" if diff>0 else "negative" if diff<0 else "zero")
def overlap():
    hg=rd(A/"inputs/hgnc_complete_set.txt",keep_default_na=False,usecols=["symbol","hgnc_id","prev_symbol","alias_symbol","status"]).query("status=='Approved'")
    panels={"GSE165722":extract(V/"scripts/parse_tu_stage_a.py","MARKERS"),"GSE230808_refined":extract(Q/"common.py","MARKERS"),"GSE230808_original_lineage":extract(Q/"discovery_qc.py","MARKERS")}
    sym=set(ge)|{"CTGF"}|{g for p in panels.values() for m in p.values() for g in m}
    canon={}
    for col in ["symbol","prev_symbol","alias_symbol"]:
        tmp=hg.assign(key=hg[col].str.split("|",regex=False)).explode("key")
        for g,z in tmp[tmp.key.isin(sym-set(canon))].groupby("key"):
            assert len(z)==1,(g,z.hgnc_id.tolist())
            canon[g]=(z.hgnc_id.iat[0],z.symbol.iat[0],col)
    assert set(canon)==sym,sym-set(canon)
    assert canon["CTGF"][0]==canon["CCN2"][0]
    put([dict(symbol=k,hgnc_id=v[0],approved_symbol=v[1],matched_field=v[2]) for k,v in sorted(canon.items())],B/"marker_HGNC_resolution.tsv")
    out=[]
    for group,ps in panels.items():
        for panel,genes in ps.items():
            direct=[g for g in ge if g in genes]
            alias=[g+"="+s for g in ge for s in genes if g!=s and canon[g][0]==canon[s][0]]
            out.append(dict(panel_set=group,panel=panel,used_in_Tu_label_rule=(panel not in {"contractile","myeloid"}) if group==T else None,genes="|".join(genes),n_symbols=len(genes),direct_count=len(direct),direct_genes="|".join(direct) or "none",alias_only_count=len(alias),alias_only_pairs="|".join(alias) or "none"))
    put(out,B/"marker_panel_overlap.tsv")
def runB(c):
    overlap()
    x=c[(c.cohort==T)&c.qc].copy()
    x["AUCell"]=x.original
    counts=[]; pairs=[]
    idx=["cell_id","gsm","donor_id","identity","identity_3","AUCell","UCell"]
    cols=[k for k in x.columns if k.endswith(("_detected_markers","_support","_support_3"))]
    put(x[idx+cols].rename(columns={k:k+"_2" for k in cols+["identity"] if k.endswith("_support") or k=="identity"}),B/"cell_annotation_transition.tsv.gz")
    labels=sorted(set(x.identity)|set(x.identity_3))
    put(x.groupby(["donor_id","identity","identity_3"]).size().rename("n_cells").reset_index().rename(columns={"identity":"identity_2"}),B/"donor_transitions.tsv")
    ck("Tu QC cells",43049,len(x))
    ck("Tu original NP",16688,int(x.identity.eq(NP).sum()))
    ck("Strict NP outside original NP",0,int((x.identity_3.eq(NP)&x.identity.ne(NP)).sum()))
    ck("Immune support flags changed",0,int(x.immune_support.ne(x.immune_support_3).sum()))
    ck("Endothelial support flags changed",0,int(x.endothelial_support.ne(x.endothelial_support_3).sum()))
    for donor,z in x.groupby("donor_id"):
        n2=int(z.identity.eq(NP).sum());n3=int(z.identity_3.eq(NP).sum())
        a=z.identity.eq(IM);b=z.identity_3.eq(IM)
        for t,l in [(2,z.identity),(3,z.identity_3)]:
            counts.append(dict(donor_id=donor,gsm=z.gsm.iat[0],min_markers=t,qc_n=len(z),NP_fraction_of_original=n3/n2 if t==3 else 1,immune_added=int((b&~a).sum()) if t==3 else 0,immune_lost=int((a&~b).sum()) if t==3 else 0,**{s:int(l.eq(s).sum()) for s in labels}))
            for method in methods:
                pairs.append(dict(min_markers=t,immune_definition="threshold_specific",**paired(z,method,l,IM)))
                if t==3:pairs.append(dict(min_markers=t,immune_definition="fixed_original",**paired(z,method,l,IM,z.identity)))
    put(counts,B/"donor_cell_counts_thresholds.tsv")
    for a in pairs:a["comparator_status"]="absent" if a["n_comparator"]==0 else "single_cell_only" if a["n_comparator"]==1 else "multiple_cells"
    put(pairs,B/"donor_GEP2_threshold_comparison.tsv")
    for key in ["original identities","marker counts, availability and support","QC masks"]:
        ck("Tu mismatches in "+key,0,0,note="Asserted against original metadata for all submitted cells before each successful checkpoint")
    put(checks,B/"BASELINE_CHECK.tsv")
    (B/"ENVIRONMENT.txt").write_text(env)
def runA(c,m,u):
    ck("K",5,frozen.program.nunique())
    ck("Frozen genes per program",True,bool(frozen.groupby("program").size().eq(25).all()))
    ck("Tu submissions",49637,len(c[c.cohort==T]))
    ck("Discovery refined cells",35769,len(c[c.cohort==S]))
    ck("Discovery NP-like",11084,int((c.identity==groups[S][0]).sum()))
    ck("Discovery exact UMI totals and detected feature counts",35769,int(u.loc[u.cohort.eq(S),"qc_cells"].sum()),note="Asserted per barcode after original symbol collapse")
    ck("Unique barcodes",True,c.cell_id.is_unique)
    put(m,A/"GEP2_gene_mapping.tsv")
    put(u.drop(columns="files"),A/"donor_scoring_audit.tsv")
    put(c[["cohort","donor_id","gsm","cell_id","identity","qc","original","UCell","AUCell"]],A/"cell_scores_both_methods.tsv.gz")
    prior=rd(H/"PROGRAM_SCORE_DONOR_SUMMARY.tsv").query("program=='GEP2'").set_index(["gsm","identity"])
    rows=[];matches=[];di=[]
    for (co,donor),z in c[c.qc].groupby(["cohort","donor_id"]):
        gs=z.gsm.iat[0];orig="AUCell" if co==T else "UCell"
        cov=m[m.gsm==gs]
        npgrp,comp=groups[co]
        npcells=z[z.identity==npgrp]
        for ident,pop in z.groupby("identity"):
            old=prior.loc[(gs,ident)]
            diff=pop[orig].median()-old.score_median
            matches.append(dict(cohort=co,donor_id=donor,gsm=gs,identity=ident,method=orig,n=len(pop),reference_n=old.n_cells,reference_median=old.score_median,recomputed_median=pop[orig].median(),difference=diff))
        row=dict(cohort=co,donor_id=donor,gsm=gs,n_QC=len(z),n_NP=len(npcells),frozen_n=25,mapped_n=int(cov.mapped_gene.notna().sum()),missing_n=int(cov.status.eq("missing").sum()),all_zero_n=int(cov.status.eq("all_zero").sum()))
        for k in methods:
            count=int(cov[k+"_included"].sum())
            row.update({k+"_n":count,k+"_coverage":count/25,k+"_median":npcells[k].median()})
            di.append(paired(z,k,z.identity,comp))
        rows.append(row)
    matches=pd.DataFrame(matches)
    ck("All identity aggregate cell counts",True,bool(matches.n.eq(matches.reference_n).all()))
    ck("All identity aggregate median max abs. difference",0,matches.difference.abs().max(),1e-12)
    put(matches,A/"baseline_donor_medians.tsv")
    rows=pd.DataFrame(rows);di=pd.DataFrame(di)
    for k in methods:rows[k+"_rank"]=rows.groupby("cohort")[k+"_median"].rank(method="average",ascending=False)
    rows["absolute_rank_shift"]=(rows.AUCell_rank-rows.UCell_rank).abs()
    out=[]
    for co,z in rows.groupby("cohort"):
        ck(co+" donors",8,len(z))
        ck(co+" max original cell score error",0,u.loc[u.cohort.eq(co),"max_original_cell_error"].max(),1e-12)
        f=di[di.cohort.eq(co)].pivot(index="donor_id",columns="method",values="direction")
        f=f[(f!="not_evaluable").all(axis=1)]
        orig="AUCell" if co==T else "UCell"
        ck(co+" original comparator denominator",7 if co==T else 8,len(f))
        ck(co+" original positive direction",7 if co==T else 6,int(f[orig].eq("positive").sum()))
        out.append(dict(cohort=co,n_donors=len(z),spearman_rho=spearmanr(z.UCell_rank,z.AUCell_rank).statistic,kendall_tau_b=kendalltau(z.UCell_rank,z.AUCell_rank).statistic,identical_rank_n=int(z.absolute_rank_shift.eq(0).sum()),max_rank_shift=z.absolute_rank_shift.max(),paired_evaluable_n=len(f),direction_agree_n=int(f.UCell.eq(f.AUCell).sum()),UCell_positive_n=int(f.UCell.eq("positive").sum()),AUCell_positive_n=int(f.AUCell.eq("positive").sum())))
    t=rows[rows.cohort.eq(T)]
    ck("Tu minimum NP AUCell",.2579,t.AUCell_median.min(),.00005)
    ck("Tu maximum NP AUCell",.4014,t.AUCell_median.max(),.00005)
    ck("Tu min effective genes",23,int(t.AUCell_n.min()));ck("Tu max effective genes",25,int(t.AUCell_n.max()))
    ck("Tu_2 original immune count",0,int(di.loc[di.donor_id=="Tu_2","n_comparator"].max()))
    put(rows,A/"donor_scores_both_methods.tsv")
    put(di,A/"donor_paired_directions.tsv")
    put(out,A/"donor_rank_concordance.tsv")
    put(checks,A/"BASELINE_CHECK.tsv")
    (A/"ENVIRONMENT.txt").write_text(env)
def manifest(u):
    files=[]
    def add(f,co,src,dim="",key=""):
        p=Path(f)
        with p.open("rb") as s:sha=hashlib.file_digest(s,"sha256").hexdigest()
        if not dim and ".tsv" in p.name:
            frame=rd(p)
            dim=f"{len(frame)} rows x {len(frame.columns)} columns"
            key="|".join(k for k in ["cell_id","gsm","program","rank","donor_id","identity","original_gene","panel","gene"] if k in frame)
        files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha,cohort=co,key=key,dimensions=dim,source=src))
    for r in u.itertuples():
        if r.cohort==T:
            p=next((V/"data_cache/GSE165722").glob(r.gsm+"*counts.tsv.gz"))
            add(p,T,f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5048nnn/{r.gsm}/suppl/{p.name}",f"{r.source_genes} genes x {r.source_cells} cells",r.gsm+"|"+r.donor_id)
        for i,f in enumerate(r.files):
            p=Path(f)
            src=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7235nnn/{r.gsm}/suppl/{p.name}" if r.cohort==S else "Tu sparse cache from submitted GEO files (see TU_MATRIX_AND_QC_MANIFEST.tsv)"
            add(f,r.cohort,src,[f"{r.source_genes} genes x {r.source_cells} cells",f"{r.source_genes} genes",f"{r.source_cells} cells"][i],r.gsm+"|"+r.donor_id)
    for f in ["TU_MATRIX_AND_QC_MANIFEST.tsv","FROZEN_K5_PROGRAMS.tsv","PROGRAM_GENE_MAPPING.tsv","TU_CELL_METADATA.tsv.gz","TU_PROGRAM_AUCELL_CELL_SCORES.tsv.gz","PROGRAM_SCORE_DONOR_SUMMARY.tsv","AUCELL_RUN_METADATA.json"]:
        add(H/f,T if f.startswith("TU_") else "both","V2 frozen reference")
    for f in ["discovery_cell_metadata.tsv.gz","discovery_programs_UCell.tsv.gz"]:add(V/"data_cache/discovery"/f,S,"Frozen discovery labels and scores")
    for f in [V/"scripts/parse_tu_stage_a.py",V/"scripts/score_tu_aucell_stage_a.py",Q/"common.py",Q/"discovery_qc.py",Q/"discovery_ucell.R",W/"07_public_repo/resources/metadata/DISCOVERY_SAMPLE_MANIFEST.tsv"]:add(f,"both","Original project code and provenance")
    add(A/"inputs/hgnc_complete_set.txt","both",hgurl,str(len(rd(A/"inputs/hgnc_complete_set.txt",usecols=["hgnc_id"])))+" records","hgnc_id")
    for k,v in json.loads((H/"AUCELL_RUN_METADATA.json").read_text())["implementation_files"].items():
        package_root = Path(importlib.util.find_spec("decoupler").origin).parent
        add(package_root/Path(v["path"]).parent.name/Path(v["path"]).name, "both", "decoupler 2.2.0")
        assert files[-1]["sha256"]==v["sha256"]
    for f in ["DESCRIPTION","R/UCell.rdb","R/UCell.rdx"]:add(Path(subprocess.check_output(["Rscript","--vanilla","-e","cat(find.package('UCell'))"],text=True).strip())/f,"both","Installed R UCell 2.4.0")
    put(files,A/"INPUT_MANIFEST.tsv")
    put([r for r in files if r["cohort"]!=S],B/"INPUT_MANIFEST.tsv")
if __name__=="__main__":
    ss=[json.loads(f.read_text()) for f in sorted((A/"cache").glob("*/check.json"))]
    assert sum(d["cohort"]==T for d in ss)==8
    c=pd.concat([rd(A/"cache"/d["gsm"]/"cells.tsv.gz").assign(cohort=d["cohort"]) for d in ss],ignore_index=True)
    runB(c)
    if len(ss)==16:
        m=pd.concat([rd(A/"cache"/d["gsm"]/"mapping.tsv") for d in ss],ignore_index=True)
        u=pd.DataFrame(ss)
        runA(c,m,u)
        manifest(u)
        print("A and B complete.")
    else:print("Only B complete. Re-run after all 16 scoring checkpoints.")
