"""Read every Parquet row back, preserving nulls and rank populations."""
from audit import *
import pyarrow.parquet as pq
pf=pq.ParquetFile('grid_path_status_full.parquet')
assert pf.num_row_groups==9 and pf.metadata.num_rows==2208915
xx=['pa_cutoff','relative_max_cutoff']
s=read("grid_summary_9combinations.tsv").set_index(xx)
k=read("grid_key_ITGB1_HIF1A_PLOD2.tsv").set_index(xx)
g=read("grid_target_summary.tsv").set_index(xx)
r=read("grid_original_representative_paths.tsv").set_index(xx)
triplets=paths().reset_index()[K+['PA']]
checks=[]
for i in range(9):
    z=pf.read_row_group(i,use_threads=False).to_pandas()
    assert len(z[xx].drop_duplicates())==1
    p,rmax=z[xx].iloc[0]
    a=s.loc[(p,rmax)]
    raw=z.raw_PRS.notna()
    keep=z.status=='RETAINED'
    act=z.PA>p
    pd.testing.assert_frame_equal(z[K+['PA']],triplets,check_dtype=False)
    assert (act.sum(),raw.sum(),keep.sum())==(a.n_pa_active,a.n_positive_prs,a.n_retained)
    assert (z.raw_PRS>a.global_max_PRS*rmax).equals(keep)
    assert (z.status.eq('ACTIVE_PRS_NA')==(act & ~raw)).all()
    assert (z.status.eq('PA_NOT_PASSED')==~act).all()
    assert (z.status.eq('POSITIVE_PRS_FILTERED_OUT')==(raw & ~keep)).all()
    for t,m in [('raw',raw),('filtered',keep)]:
        u=z[m]
        for tag,group in [('fidelity','Target'),('specificity','Receptor')]:
            col=t+'_'+tag
            assert z.loc[~m,col].isna().all()
            sums=u.groupby(group).raw_PRS.transform("sum")
            assert np.allclose(u[col+'_denom_PRS'],sums,rtol=1e-12,atol=1e-15)
            assert np.allclose(u[col],u.raw_PRS/sums,rtol=1e-12,atol=1e-15)
        for scope in ['global','target','receptor']:
            by=u if scope=='global' else u.groupby(scope.capitalize())
            col=t+'_rank_'+scope
            assert z.loc[~m,col].isna().all()
            assert (u[col]==by.raw_PRS.rank(method='min',ascending=False)).all()
    test=g.loc[(p,rmax)]
    no=test.target_status.eq('NOT_TESTED')
    stages=['n_pa_active','n_positive_prs','n_active_prs_na','n_positive_filtered_out','n_retained']
    assert len(test)==25 and no.sum()==6 and test.loc[no,stages].isna().all().all()
    for j in test[~no].itertuples():
        target=z.Target==j.Target
        assert [j.n_tested,j.n_pa_active,j.n_positive_prs,j.n_retained]==[target.sum(),(act&target).sum(),(raw&target).sum(),(keep&target).sum()]
    detail=pd.concat([k.loc[[(p,rmax)]],r.loc[[(p,rmax)]]]).reset_index(drop=True)
    c=[x for x in z.columns if x not in xx+K]
    detail=detail.set_index(K)
    zz=z.set_index(K).reindex(detail.index)
    assert (zz.status==detail.status).all()
    for col in c:
        if col=='status':continue
        assert np.allclose(zz[col].astype(float),detail[col].astype(float),rtol=1e-12,atol=1e-15,equal_nan=True)
    checks.append(dict(pa_cutoff=p,relative_max_cutoff=rmax,n_read=len(z),triplet_and_pa="PASS",stage_counts_and_status="PASS",
                   missingness="PASS",official_shares_and_denominators="PASS",prs_ranks="PASS",GEP2_counts="PASS",key_and_4DE_values="PASS"))
assert len(set((r["pa_cutoff"],r["relative_max_cutoff"]) for r in checks))==9
save(checks,"GRID_QC.tsv")
print("PASS",pf.metadata.num_rows,"triplet settings;",pf.metadata.num_columns,"columns")
