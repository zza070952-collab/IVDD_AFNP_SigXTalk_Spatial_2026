"""Assemble the full grid from the outputs of the official R implementation."""
from audit import *
import pyarrow.parquet as pq
from collections import defaultdict
key=("ITGB1","HIF1A","PLOD2")
genes=gep()
candidates=("PLOD2","CCN2","PRSS23")
tt=paths()
rp=reps()
baseline=metric(.75,"retained0.01")
bhit=set(baseline.index)
btop=baseline.PRS.idxmax()
topt=baseline.groupby(level="Target").PRS.idxmax().to_dict()
raw_top0=metric(.75,'positive').PRS.idxmax()
assert raw_top0==btop
orig=set(rp.index)|{btop,key}|{topt[g] for g in genes if g in topt}
keys=sorted(orig)
sel=set((F/"input/targets.txt").read_text().splitlines())
tested=set(tt.index.get_level_values("Target"))
K0=["pa_cutoff","relative_max_cutoff"]
statuses=["PA_NOT_PASSED","ACTIVE_PRS_NA","POSITIVE_PRS_FILTERED_OUT","RETAINED"]
summary=[];targets=[];detail=[];config=[];pairaudit=[]
def indexed(rank_input,tag):
    z=rank_input.copy()
    z["rank_global"]=z.PRS.rank(method="min",ascending=False).astype("Int32")
    z["rank_target"]=z.groupby(level="Target").PRS.rank(method="min",ascending=False).astype("Int32")
    z["rank_receptor"]=z.groupby(level="Receptor").PRS.rank(method="min",ascending=False).astype("Int32")
    return z.add_prefix(tag+"_")
def same(a,b):return set(a)==set(b)
def population(z,trip):
    return [len(z),int((z.index.get_level_values("Target")==trip[2]).sum()),
                   int((z.index.get_level_values("Receptor")==trip[0]).sum())]
def porder(p):
    return read(C/("PA"+str(p))/"pair_order.tsv").fillna({"receptor_predictors":""}).set_index("pair",verify_integrity=True)
def audit_pair(p,ordr,ord0,raw):
    d=ordr.join(ord0,rsuffix="_base",how="inner")
    seed=d.task_seed==d.task_seed_base
    same_pred=d.receptor_predictors==d.receptor_predictors_base
    x=dict(pa_cutoff=p,active_pairs=len(ordr),shared_pairs_vs_baseline=len(d),same_ordered_predictors=int(same_pred.sum()),
           same_pair_seed=int(seed.sum()),same_predictors_and_seed=int((same_pred&seed).sum()))
    eq=set(d.index[seed&same_pred])
    ref=metric(.75,"positive")
    def sub(z):
        pairs=z.index.get_level_values("SSC")+"_"+z.index.get_level_values("Target")
        return z[pairs.isin(eq)]
    a,b=sub(raw),sub(ref)
    x["matched_input_returned_paths"]=len(a)
    x["matched_input_path_key_differences"]=len(set(a.index)^set(b.index))
    x["matched_input_max_abs_PRS_difference"]=(a.PRS-b.PRS).abs().max()
    if p!=.75:
        diag=read(C/("PA"+str(p))/"pair_diagnostics.tsv").set_index("pair")
        assert diag.index.equals(ordr.index) and np.array_equal(diag.i,ordr.task_i)
        x.update(n_ranger_models=int((diag.model_class=="ranger").sum()),n_task_errors=int(diag.error.notna().sum()),
                 n_null_models=int((diag.model_class=="NULL").sum()))
    pairaudit.append(x)
def pass_counts(z):
    return z.groupby(level="Target").size().to_dict()
ord0=porder(.75)
out=Path("grid_path_status_full.parquet")
writer=None
for pa in [.5,.75,.9]:
    raw=metric(pa,"positive"); ordr=porder(pa); audit_pair(pa,ordr,ord0,raw)
    active=tt[tt.PA>pa]
    assert set(raw.index)<=set(active.index) and raw.PRS.gt(1e-5).all()
    post=raw[~raw.index.get_level_values("Target").str.contains(r"^(?:MT-|RPL|RPS|mt-|Rpl|Rps)")]
    max_prs=post.PRS.max()
    assert len(post)==len(raw)  # all tags were excluded before receiver target selection
    state0=tt.join(indexed(raw,"raw"),validate="1:1")
    state0["PRS_fraction_of_max"]=state0.raw_PRS/max_prs
    ntest,na,nraw=map(pass_counts,[tt,active,raw])
    for rel in [.005,.01,.05]:
        labels=dict(pa_cutoff=pa,relative_max_cutoff=rel)
        selected=metric(pa,"retained"+str(rel))
        keep=set(selected.index)
        assert keep==set(post[post.PRS>max_prs*rel].index)
        assert (selected.PRS==raw.reindex(selected.index).PRS).all()
        d=state0.join(indexed(selected,"filtered").drop(columns="filtered_PRS"),validate="1:1")
        d["status"]=np.select([d.PA<=pa,d.raw_PRS.isna(),d.filtered_rank_global.isna()],statuses[:3],default="RETAINED")
        cnt=d.status.value_counts().to_dict()
        assert [cnt.get(s,0) for s in statuses]==[len(tt)-len(active),len(active)-len(raw),len(raw)-len(keep),len(keep)]
        d=d.assign(**labels)
        chunk=pyarrow.Table.from_pandas(d.reset_index(),preserve_index=False)
        if writer is None:
            writer=pq.ParquetWriter(str(out)+".tmp",chunk.schema,compression="zstd",compression_level=9)
        writer.write_table(chunk,row_group_size=len(tt))
        nfil=pass_counts(selected)
        for gi,g in enumerate(genes):
            gs=dict(**labels,gep2_rank=gi+1,Target=g,selected_receiver_target=g in sel,
                    HGNN_target_tested=g in tested,n_tested=ntest.get(g,0))
            if g not in tested:
                gs.update(target_status="NOT_TESTED")
            else:
                nt,nactive,npos,nkeep=(v.get(g,0) for v in [ntest,na,nraw,nfil])
                s=next(st for n,st in zip((nkeep,npos,nactive,nt),reversed(statuses)) if n)
                g0={k for k in bhit if k[2]==g}
                baseline_top=topt.get(g)
                gs.update(target_status=s,n_pa_not_passed=nt-nactive,n_pa_active=nactive,n_positive_prs=npos,n_active_prs_na=nactive-npos,
                          n_positive_filtered_out=npos-nkeep,n_retained=nkeep,n_baseline_retained=len(g0),
                          n_baseline_retained_here=len(keep&g0),baseline_top_triplet=" / ".join(baseline_top),
                          baseline_top_status=d.at[baseline_top,'status'])
            targets.append(gs)
        small=d.reindex(keys)
        for trip,x in small.iterrows():
            name=(rp.at[trip,"panel"] if trip in rp.index else None)
            pair=trip[1]+"_"+trip[2]
            pp=ordr.loc[pair].to_dict() if pair in ordr.index else {}
            td=dict(**labels,**dict(zip(K,trip)),original_panel=name,
                    panel_row=(rp.at[trip,"row"] if name else None),key_path=trip==key,
                    baseline_global_max=trip==btop,
                    baseline_GEP2_target_max=(trip[2] in genes and trip==topt.get(trip[2])),
                    baseline_PRS=baseline.at[trip,"PRS"],global_max_PRS=max_prs,absolute_cutoff=rel*max_prs,
                    **pp)
            td.update(x.to_dict())
            for tag,z in [("raw",raw),("filtered",selected)]:
                for scope,n in zip(["global","target","receptor"],population(z,trip)):
                    td[tag+'_rank_'+scope+'_n']=n
            detail.append(td)
        config.append(dict(**labels,fit="FROZEN_RAW_RDS" if pa==.75 else "NEW_OFFICIAL_FIT",
                         seed=20261017,seed_rule="20261017 + 1-based TFTG position",workers=4,threads=1,trees=500,mtry=3,
                         importance="permutation",expression_cutoff=0.1,coexpression_cutoff=0.1,collection_gt=1e-5,
                         remove_genes=True,pa_operator=">",prs_operator=">",active_ssc_target_pairs=len(ordr),
                         metrics="rerun official matrices",status="COMPLETED"))
        summary.append(dict(**labels,n_tested=len(tt),n_pa_not_passed=len(tt)-len(active),n_pa_active=len(active),
            n_positive_prs=len(raw),n_active_prs_na=len(active)-len(raw),n_gene_prefix_excluded=len(raw)-len(post),
            n_positive_filtered_out=len(raw)-len(keep),n_retained=len(keep),n_GEP2=25,
            n_GEP2_tested=len(set(genes)&tested),n_GEP2_not_tested=len(set(genes)-tested),
            n_GEP2_any_retained=len(set(genes)&set(nfil)),n_GEP2_any_positive=len(set(genes)&set(nraw)),
            **{g+"_retained":nfil.get(g,0) for g in candidates},
            global_max_PRS=max_prs,max_triplet=" / ".join(post.PRS.idxmax()),absolute_cutoff=max_prs*rel,
            key_path_status=d.at[key,"status"],baseline_global_max_status=d.at[btop,"status"],
            n_overlap_baseline=len(keep&bhit),fraction_of_baseline_retained=len(keep&bhit)/len(bhit),
            jaccard_baseline=len(keep&bhit)/len(keep|bhit),
            n_4D_retained=len(keep&set(rp[rp.panel=="4D"].index)),
            n_4E_retained=len(keep&set(rp[rp.panel=="4E"].index))))
        print(labels,cnt,flush=True)
writer.close()
Path(str(out)+".tmp").replace(out)
assert pq.ParquetFile(out).metadata.num_rows==len(tt)*9
save(config,'grid_run_config.tsv')
save(summary,'grid_summary_9combinations.tsv')
save(pairaudit,'grid_forest_pair_audit.tsv')
def nullable(t):
    t=pd.DataFrame(t)
    for c in t:
        if c in ['task_i','task_seed','panel_row'] or c.startswith('n_') or '_rank_' in c:t[c]=t[c].astype("Int64")
    return t
save(nullable(targets),'grid_target_summary.tsv')
z=nullable(detail)
save(z[z.key_path],'grid_key_ITGB1_HIF1A_PLOD2.tsv')
save(z[z.original_panel.notna()].sort_values(K0+['original_panel','panel_row']),'grid_original_representative_paths.tsv')
save(z[z.baseline_global_max|z.baseline_GEP2_target_max],'grid_baseline_maximum_paths.tsv')
z['retained']=z.status.eq("RETAINED")
stable=z.groupby(K,as_index=False).agg(original_panel=('original_panel','first'),panel_row=('panel_row','first'),
    key_path=('key_path','first'),baseline_global_max=('baseline_global_max','first'),
    baseline_GEP2_target_max=('baseline_GEP2_target_max','first'),baseline_PRS=('baseline_PRS','first'),
    n_combinations=('retained','size'),n_retained=('retained','sum'),best_global_rank=('filtered_rank_global','min'),
    worst_global_rank=('filtered_rank_global','max'),best_target_rank=('filtered_rank_target','min'),
    worst_target_rank=('filtered_rank_target','max'))
assert (stable.n_combinations==9).all()
save(stable,'grid_path_retention.tsv')
