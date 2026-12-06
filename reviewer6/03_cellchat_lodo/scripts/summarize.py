"""Summarize the seven CellChat exports. Run from 03_cellchat_lodo."""
from pathlib import Path
import hashlib
import pandas as pd
import numpy as np

def read(name):
    return pd.read_csv(name,sep="\t",float_precision="round_trip")
def save(x,name):
    x.to_csv(name,sep="\t",index=False,na_rep="NA")
man=read("full_and_lodo_input_manifest.tsv")
cells=read("fixed_cell_labels.tsv")
runs=list(man.run)
assert runs[0]=="FULL" and len(runs)==7 and man.status.eq("COMPLETED").all()
st=read("audit/database_subunits.tsv").set_index("key").subunits
records=[];nets=[];keys=["target","interaction_name"]
focus=["NP_GEP2_high","NP_GEP2_low"]
for row in man.itertuples():
    id=row.run
    m=cells[cells.donor_id.ne(id)]
    assert hashlib.sha256("\n".join(m.cell_id).encode()).hexdigest()==row.cell_id_order_sha256
    assert len(m)==row.n_cells and m.donor_id.nunique()==row.n_donors
    assert all(m.bridge_group.eq(x).sum()==getattr(row,x) for x in ['AF_stromal']+focus)
    net=read(f"folds/{id}.net.tsv.gz").assign(run=id)
    nets.append(net)
    d=read(f"folds/{id}.lr.tsv.gz").rename(columns={'prob':'probability','pval':'algorithm_P'})
    d.insert(0,"run",id)
    assert not d.duplicated(["source"]+keys).any()
    assert len(d)==row.n_all_directions_returned and (d.probability>0).all() and (d.algorithm_P<1).all()
    for k in ["ligand","receptor"]:
        d[k+"_subunits"]=d[k].map(st)
        assert d[k+"_subunits"].notna().all()
    d=d.sort_values(["source","target","probability","interaction_name"],ascending=[True,True,False,True])
    d["rank_all"]=d.groupby(["source","target"]).cumcount()+1
    ok=d.algorithm_P<.05
    d["rank_P_lt_005"]=(d[ok].groupby(["source","target"]).cumcount()+1).astype("Int64")
    d["status"]=np.where(ok,"P_LT_005","P_GE_005")
    expected=net[(net.array_prob>0) & (net.array_p<1)].set_index(keys)
    actual=d[(d.source=="AF_stromal")&d.target.isin(focus)].set_index(keys)
    assert set(expected.index)==set(actual.index)
    for k,l in [('probability','array_prob'),('algorithm_P','array_p')]:
        assert np.array_equal(actual[k].values,expected.loc[actual.index,l].values)
    records.append(d)
allr=pd.concat(records,ignore_index=True)
save(allr,"lodo_all_LR.tsv.gz")
d=allr[(allr.source=="AF_stromal")&allr.target.isin(focus)].copy()
import os
order_ref=Path(os.environ["IVDD_CACHE_ROOT"])/"IVDD_FCDB_MANUSCRIPT_V4_20261024/03_tables/communication_spatial/Figure3_B_top18_LR.tsv"
if order_ref.exists():
    top=d.query("run=='FULL' and target=='NP_GEP2_high'").sort_values("rank_all").head(18)
    ref=read(order_ref)
    assert top.interaction_name.to_list()==ref.interaction_name.to_list()
    assert np.allclose(top.probability,ref.prob,atol=1e-15,rtol=0)
    assert np.array_equal(top.algorithm_P,ref.pval)
    print("PASS: all 18 top-ranked Figure 4B keys in order, with probabilities and P values. Reference",order_ref,
          hashlib.sha256(order_ref.read_bytes()).hexdigest())
    provenance=read("INPUT_MANIFEST.tsv")
    if str(order_ref.as_posix()) not in set(provenance.path):
        provenance.loc[len(provenance)]=[order_ref.as_posix(),order_ref.stat().st_size,hashlib.sha256(order_ref.read_bytes()).hexdigest(),
                                         "Pre-renumbering Figure 3B (now 4B) top 18 source data, relative to Task C"]
        save(provenance,"INPUT_MANIFEST.tsv")
else:
    print("Original Figure 4B input table absent. Figure comparison skipped.")
meta=["source","target","interaction_name","ligand","receptor","ligand_subunits","receptor_subunits"]
u=d[meta].drop_duplicates()
assert not u.duplicated(keys).any()
panel=pd.concat([u.assign(run=r) for r in runs],ignore_index=True)
stats=["probability","algorithm_P","rank_all","rank_P_lt_005","status"]
panel=panel.merge(d[keys+['run']+stats],on=keys+["run"],how="left",validate="one_to_one")
panel=panel.merge(pd.concat(nets),on=keys+["run"],how="left",validate="one_to_one")
mask=panel.status.isna()
panel.loc[mask,"status"]=np.select([panel.array_prob.isna(),panel.array_prob.eq(0),panel.array_p.eq(1)],
  ["NOT_SCREENED_IN","ARRAY_PROB_ZERO","EXCLUDED_P_ONE"],default="UNRESOLVED")[mask]
assert not panel.status.eq("UNRESOLVED").any()
panel=panel.drop(columns=["array_prob","array_p"])
panel["rank_all"]=panel.rank_all.astype("Int64")
save(panel,"lodo_AF_union_status.tsv.gz")
save(panel[panel.ligand=="FN1"],"lodo_key_FN_LR.tsv")
ret=[]
for _,g in panel.groupby(keys,sort=False):
    e=g.set_index("run")
    full=e.loc["FULL"]
    xx=e.loc[runs[1:]]
    p=xx.probability.dropna()
    n=len(p);t=xx.status.eq("P_LT_005").sum()
    item={**full[meta].to_dict(),**{"full_"+k:full[k] for k in stats},"n_folds":6,
          "n_returned":n,"n_P_lt_005":t,"returned_fraction":n/6,"P_lt_005_fraction":t/6,
          "prob_min":p.min(),"prob_median":p.median() if n else np.nan,"prob_max":p.max(),
          "donor_at_min":"|".join(p.index[p==p.min()]) or None,
          "donor_at_max":"|".join(p.index[p==p.max()]) or None,
          "rank_min":xx.rank_all.min(),"rank_max":xx.rank_all.max()}
    item.update({r:xx.loc[r,"status"] for r in runs[1:]})
    ret.append(item)
ret=pd.DataFrame(ret)
pool=ret[ret.full_probability.notna()]
save(pool,"lodo_LR_retention.tsv")
save(ret[ret.full_probability.isna()],"lodo_fold_only_LR.tsv")
save(ret[ret.ligand=="FN1"],"lodo_FN_retention.tsv")
counts=[]
for (r,g),xx in d.groupby(["run","target"]):
    ref=pool[pool.target==g]
    passes=xx.loc[xx.status=="P_LT_005","interaction_name"]
    counts.append(dict(run=r,target=g,returned=len(xx),P_lt_005=len(passes),
         original_returned=xx.interaction_name.isin(ref.interaction_name).sum(),
         original_P_lt_005_kept=passes.isin(ref.loc[ref.full_status=="P_LT_005","interaction_name"]).sum()))
save(pd.DataFrame(counts),"lodo_run_summary.tsv")
dist=[]
for g in focus:
    sub=pool[pool.target==g]
    for name,vals in [("Returned",sub.n_returned),("P_LT_005",sub[sub.full_status=="P_LT_005"].n_P_lt_005)]:
        for i in range(7):
            dist.append(dict(target=g,criterion=name,folds=i,n_full=len(vals),records=(vals==i).sum()))
save(pd.DataFrame(dist),"retention_distribution.tsv")
print("PASS: all seven ordered cell hashes, group counts and array-versus-export comparisons.")
print(pd.DataFrame(counts).to_string(index=False))
print(ret.loc[ret.ligand=="FN1",["target","receptor","n_returned","n_P_lt_005","prob_min","prob_max","rank_min","rank_max"]].to_string(index=False))
