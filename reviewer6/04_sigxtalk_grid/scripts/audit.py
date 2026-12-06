"""Check frozen inputs, model provenance and original ordered paths."""
from pathlib import Path
import os,sys,json,hashlib,platform
import pandas as pd, numpy as np, pyarrow
O=Path(os.environ["O"])
M=O/"02_sigxtalk_official_new"
F=M/"formal_new"
S=O.parent/"IVDD_FCDB_MANUSCRIPT_V4_20261024/03_tables/communication_spatial"
K=["Receptor","SSC","Target"]
PIN="4d8055c6c9539ff9e6875d0e731d933cb2dd69f9"
C=Path("checkpoints")
repfiles={"4D":S/"Figure3_D_representative_paths.tsv","4E":S/"Figure3_E_official_fidelity_specificity.tsv"}
def read(p):
    return pd.read_csv(p,sep="\t",float_precision="round_trip")
def save(t,name):
    (t if isinstance(t,pd.DataFrame) else pd.DataFrame(t)).to_csv(name,sep="\t",index=False,na_rep="NA")
def sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for x in iter(lambda:f.read(1048576),b""): h.update(x)
    return h.hexdigest()
def paths():
    return pd.read_csv(next((F/"hgnn_outputs").glob("*/pathways_*.csv")),float_precision="round_trip").rename(
        columns={"TF":"SSC","TG":"Target","pred_label":"PA"}).set_index(K,verify_integrity=True)
def gep():
    return read(O/"01_human_programs/FROZEN_K5_PROGRAMS.tsv").query("program=='GEP2'").sort_values('rank').gene.to_list()
def metric(p,tag):
    return read(C/("PA"+str(p))/(tag+".tsv.gz")).set_index(K,verify_integrity=True)
def reps():
    return pd.concat([read(f).rename(columns={"TF":"SSC","TG":"Target"}).assign(panel=name,row=lambda t:np.arange(len(t))+1)
                 for name,f in repfiles.items()]).set_index(K,verify_integrity=True)
def run():
    print(sys.version,platform.platform(),"pandas",pd.__version__,"numpy",np.__version__,"pyarrow",pyarrow.__version__)
    cfg=json.loads((O/"configs/sigxtalk.actual.json").read_text())
    hg=json.loads((F/"audit/HGNN_STATUS.json").read_text())
    pr=json.loads((F/"audit/NEW_INPUT_PROVENANCE.json").read_text())
    lock=json.loads((O/"scripts/sigxtalk_upstream_lock.json").read_text())
    checks=[]
    def check(k,v,ref,why="Exact match",tol=0):
        ok=bool(abs(v-ref)<=tol if tol else v==ref)
        checks.append(dict(check=k,observed=v,expected=ref,tolerance=tol,status="PASS" if ok else "FAIL",note=why))
        save(checks,"BASELINE_CHECK.tsv")
        if not ok:raise ValueError(checks[-1])
    check("SigXTalk commit",lock["commit"],PIN)
    check("HGNN result status",hg["status"],"DONE")
    check("HGNN seed",hg["seed"],20261017)
    check("HGNN epochs",hg["epochs_completed"],100)
    check("Configuration SHA256",sha(O/"configs/sigxtalk.actual.json"),pr["config_sha256"])
    for k,v in dict(datatype="data",exp_threshold=.1,CCC_threshold=.1,Fisher_threshold=1).items():check("prepare_"+k,pr["prepare_parameters"][k],v)
    def relocated(p):
        parts=Path(p).parts
        hit=next(i for i,v in enumerate(parts) if v.startswith("IVDD_FCDB_OFFICIAL_") or v.startswith("IVDD_CROSSCOHORT_"))
        return O.parent.joinpath(*parts[hit:])
    expect={relocated(r.path):r.sha256 for r in read(M/"NEW_RUNTIME_ARTIFACT_HASHES.tsv").itertuples()}
    others=[O/"configs/sigxtalk.actual.json",O/"01_human_programs/FROZEN_K5_PROGRAMS.tsv", M/"NEW_RUNTIME_ARTIFACT_HASHES.tsv",*repfiles.values()]
    others.extend(O/"scripts"/s for s in ["sigxtalk_upstream_lock.json","sigxtalk_common.R","05_sigxtalk_prs.R","03_prepare_sigxtalk.R","04_run_sigxtalk_hgnn.sh"])
    others.extend(F/"tables"/(s+".tsv") for s in ["CELLCHAT_ALL_SOURCE_TARGET_LR","FOCUS_LR_COMPLEX_ALL","LR_COMPLEX_COMPONENTS","SENDER_RECEIVER_INPUT","TARGET_GENE_SELECTION_ALL","ALL_TESTED_NEW_AXES_WITH_PRS","PREPARE_LR_RECEIVER_FILTER_AUDIT"])
    for rel,h in lock["git_blob_sha1"].items():
        p=O/cfg["official_source"]/rel
        b=p.read_bytes(); others.append(p)
        check("git-blob "+rel,hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest(),h)
    dims={"receiver_logCP10K_new.rds":"11414 genes x 810 NP_GEP2_high cells",
          "seurat_new_raw_count_input.rds":"36601 genes x 2520 pooled cells (provenance)",
          "cellchat_full_new.rds":"2520 cells, 3 groups (provenance)",
          "cellchat_scoped_for_PrepareInput_new.rds":"AF_stromal to NP_GEP2_high (provenance)",
          "PRS_raw_new.rds":"34787 paths x 4 columns", "targets.txt":"200 selected genes",
          "counts.mtx.gz":"36601 genes x 2520 cells (provenance)"}
    manifest=[]
    for p in sorted(set(expect)|set(others)):
        digest=sha(p); dim=dims.get(p.name,"NA")
        if p.suffix in {".tsv",".csv"}:
            with p.open('rb') as f:
                first=f.readline().strip()
                ncol=len(first.split(b"\t" if p.suffix==".tsv" else b"," if b"," in first else b" "))
                dim=f"{sum(1 for _ in f)} rows x {ncol} header fields"
        manifest.append(dict(task="D",path=str(p),bytes=p.stat().st_size,sha256=digest,dimensions=dim,
            source=("Pinned SigXTalk "+PIN if 'official_upstream' in str(p) else "Frozen pooled GSE230808, IVDD_AFNP_GEP2_NEW_20261022" if p not in repfiles.values() else "Manuscript v4 panel triplets, renumbered to Fig. 4"),
            historical_sha256=expect.get(p),hash_status="MATCH" if expect.get(p)==digest else "NO_REFERENCE" if p not in expect else "MISMATCH"))
    save(manifest,'INPUT_MANIFEST.tsv')
    check('Frozen runtime file hashes matched',sum(t['hash_status']=='MATCH' for t in manifest),len(expect))
    meta=read(F/"input/selected_cell_metadata.tsv")
    check("Pooled IDs",meta.cell_id.nunique(),2520)
    check("Donors",meta.donor_id.nunique(),6)
    for n,c in [('AF_stromal',900),('NP_GEP2_high',810),('NP_GEP2_low',810)]:
        check(n,int((meta.bridge_group==n).sum()),c)
    lr=read(F/'tables/FOCUS_LR_COMPLEX_ALL.tsv')
    check('AF-high LR rows',len(lr),103)
    check('AF-high algorithm-derived P < 0.05',int((lr.pval<.05).sum()),73)
    cc=read(F/'tables/LR_COMPLEX_COMPONENTS.tsv')
    link=lr.merge(cc,on=['source','target','ligand','interaction_name'],validate='1:m')
    check('Original component links',len(link),len(cc))
    save(link,'frozen_LR_component_join.tsv')
    for g in ['ITGA3','ITGA5']:
        check('FN1 component links '+g,sorted(link[(link.ligand=='FN1')&(link.receptor==g+'_ITGB1')].receptor_component)==[g,'ITGB1'],True)
    selected=(F/"input/targets.txt").read_text().splitlines()
    prep=pd.read_csv(F/"inputs/TFTGDB.csv",sep=r"\s+")
    check("Receiver targets selected",len(set(selected)),200)
    check("Input targets prepared",prep.TG.nunique(),198)
    check("ITGB1 selected as target", "ITGB1" in selected,False)
    pa=paths()
    check("HGNN unique tested triplets",len(pa),245435)
    check("Complete finite PA",int((np.isfinite(pa.PA)).sum()),len(pa))
    check("Triplet targets subset prepared",set(pa.index.get_level_values("Target")).issubset(prep.TG),True)
    genes=gep()
    check("Frozen GEP2 size",len(set(genes)),25)
    check("GEP2 tested as downstream targets",len(set(genes)&set(pa.index.get_level_values("Target"))),19)
    raw=metric(.75,'positive');fil=metric(.75,'retained0.01')
    check("PA > 0.75",int((pa.PA>.75).sum()),40214)
    check("PRS returned",len(raw),34787)
    check("Active without PRS",int((pa.PA>.75).sum()-len(raw)),5427)
    check("Filtered",len(fil),6192)
    for g,n in [('PLOD2',27),('CCN2',79),('PRSS23',68)]:
        check('Filtered '+g,len(fil.xs(g,level="Target")),n)
    full=read(F/"tables/ALL_TESTED_NEW_AXES_WITH_PRS.tsv").rename(columns={'TG':'Target','TF':'SSC'}).set_index(K,verify_integrity=True)
    check("All original path keys",len(pa.index.symmetric_difference(full.index)),0)
    full=full.reindex(pa.index)
    check("Max PA error",np.abs(pa.PA-full.pred_label).max(),0,"Decimal-text precision",1e-12)
    for col,mask in [('PA_threshold_pass',pa.PA>.75),('positive_official_PRS_returned',pa.index.isin(raw.index)),('PRS_relative_max_filter_pass',pa.index.isin(fil.index))]:
        check("Status disagreements "+col,int((full[col]!=mask).sum()),0)
    check('PRS NA mismatches',int((full.PRS.isna()!=~pa.index.isin(raw.index)).sum()),0)
    for u,z in [("RAW",raw),("FILTERED",fil)]:
        m=read(F/("prs_outputs/FID_SPE_"+u+"_UNIVERSE_OFFICIAL_NEW.tsv")).set_index(K,verify_integrity=True)
        check(u+" metric path mismatches",len(z.index.symmetric_difference(m.index)),0)
        for col,old in zip(z.columns,["PRS","fidelity_target_all","specificity_receptor_all","fidelity_denominator_PRS","specificity_denominator_PRS"]):
            check(u+' max absolute difference '+col,float(abs(z[col]-m[old]).max()),0,'Decimal-text precision',1e-10)
    rp=reps()
    check('Figure 4D triplets',int((rp.panel=='4D').sum()),12)
    check('Figure 4E triplets',int((rp.panel=='4E').sum()),3)
    check('Representative path keys absent',len(rp.index.difference(fil.index)),0)
    check('Figure 4D/E PRS max error',float(abs(fil.reindex(rp.index).PRS-rp.PRS).max()),0,'Decimal-text precision',1e-12)
    for col,old in [('fidelity','fidelity_target_all'),('specificity','specificity_receptor_all')]:
        e=rp[rp.panel=='4E']
        check('Figure 4E '+col+' max error',float(abs(fil.reindex(e.index)[col]-e[old]).max()),0,'Decimal-text precision',1e-12)
    print('Checks passed',len(checks),'Inputs',len(manifest),'Tested downstream targets',pa.index.get_level_values('Target').nunique())
    print('Key path',raw.loc[('ITGB1','HIF1A','PLOD2')].to_dict())
if __name__=="__main__": run()
