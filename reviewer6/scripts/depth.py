"""Run with IVDD root and new output directory. Uses the original spatial sampler."""
import sys,time,json,platform
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.sparse import load_npz
start=time.monotonic()
root,out=map(Path,sys.argv[1:])
v=root/'IVDD_FCDB_OFFICIAL_SIGXTALK_REPRO_20261022'
s=root/'IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2/03_spatial_GSE287499'
sys.path.insert(0,str(v/'scripts'))
import spatial_depth_check as old
out.mkdir(exist_ok=True,parents=True)
print(sys.argv,platform.python_version(),np.__version__,pd.__version__,scipy.__version__,flush=True)
inputs=[]
def track(p,shape=''):
 inputs.append(dict(path=str(p),bytes=p.stat().st_size,sha256=old.sha(p),dimensions=str(shape)))
 return p
def read(path):
 t=pd.read_csv(path,sep='\t',keep_default_na=False);track(path,t.shape);return t
def save(name,records):
 t=pd.DataFrame(records);t.to_csv(out/name,index=False,sep='\t',na_rep='NA');return t
track(Path(old.__file__))
roi=track(v/'07_public_repo/configs/frozen_spatial_rois.json')
config=json.loads(track(v/'configs/spatial_depth100.json').read_text())
assert old.sha(roi)==config['expected_roi_sha256']
capes=json.loads(roi.read_text())['captures']
frozen=read(s/'SPATIAL_PROGRAM_AND_GENE_SOURCE.tsv.gz').set_index('spot_id')
meta=read(s/'roi_validation/DISC_AF_NP_ROI_METADATA.tsv.gz').set_index('spot_id').loc[frozen.index]
assert (meta[['disc_id','anatomical_region']]==frozen[['disc_id','anatomical_region']]).all().all()
assert np.allclose(meta[['x_fullres','y_fullres']],frozen[['x_fullres','y_fullres']],rtol=0,atol=1e-9)
members=read(s/'PROGRAM_MEMBERS_USED_IN_SPATIAL_SCORE.tsv')
base=read(v/'03_spatial_gse287499/DEPTH_DISC_PAIR_COMPARISON.tsv').set_index('disc_id')
bins=read(v/'03_spatial_gse287499/DEPTH_SENSITIVITY_VALUES.tsv').set_index('spot_id')
seeds=range(20261022,20261122)
save('seed_manifest.tsv',[dict(seed=i,depths='50,100,200,500',stream='original stable_rng(seed,capture,spot_id)') for i in seeds])
cache={};checks=[];mapped=[]
for cap in capes:
 k=cap['capture_id'];f=s/'prepared48'/k
 x=load_npz(f/'counts48_symbols_qc.npz').tocsr();track(f/'counts48_symbols_qc.npz',x.shape)
 assert np.all(x.data>=0) and np.all(x.data==np.floor(x.data))
 x=x.astype(np.int64);x.eliminate_zeros()
 a=read(f/'BIN48_METADATA_QC.tsv.gz');genes=read(f/'MOUSE_SYMBOL_FEATURES.tsv')
 assert x.shape==(len(a),len(genes)) and a.spot_id.is_unique and genes.mouse_gene_symbol.is_unique
 t=frozen.loc[a.spot_id].reset_index()
 assert (t.capture_id==k).all() and np.allclose(t[['x_fullres','y_fullres']],a[['x_fullres','y_fullres']],rtol=0,atol=1e-9)
 total=np.asarray(x.sum(axis=1)).ravel()
 assert np.array_equal(total,t.n_counts)
 m=members[(members.capture_id==k)&(members.program=='GEP2')&old.truth(members.strict_one_to_one_native_feature)]
 assert m.mouse_symbol.is_unique and m.human_gene.is_unique
 mapped.append(m); cols=pd.Index(genes.mouse_gene_symbol).get_indexer(m.mouse_symbol);assert min(cols)>=0
 sc=old.normalized_score(x,total,cols)
 err=np.max(abs(sc-t.GEP2_mean_log1p_CP10k));assert err<1e-9
 checks.append(dict(check=k+' original all-bin score max error',observed=err,status='PASS'))
 t['score']=sc
 for (disc,reg),group in t[t.anatomical_region.isin(['NP_CORE','AF_CORE'])].groupby(['disc_id','anatomical_region']):
  rows=[]
  for i,row in group.iterrows():
   lo,hi=x.indptr[i:i+2]
   rows.append((row.spot_id,int(total[i]),row.score,x.data[lo:hi].copy(),np.isin(x.indices[lo:hi],cols),len(cols)))
  cache[k,disc,reg[:2]]=rows
save('fixed_available_members.tsv',pd.concat(mapped))
assert len(cache)==16
elig=[];res=[];repro=[];binerr=[];bin_draws=0
for depth in [100,50,200,500]:
 subset={key:[r for r in rows if r[1]>=depth] for key,rows in cache.items()}
 pairs=sorted(set((k,d) for k,d,_ in cache))
 ok={(k,d):min(len(subset[k,d,g]) for g in ['NP','AF'])>=5 for k,d in pairs}
 ncap={k:sum(b for (c,d),b in ok.items() if c==k) for k,_ in pairs}
 main=min(ncap.values())>=3
 for k,d in pairs:
  row=dict(depth=depth,capture=k,disc=d,local_pair=ok[k,d],capture_pairs=ncap[k],main_evaluable=main,main_included=main and ok[k,d])
  reasons=[]
  for g in ['NP','AF']:
   row[g+'_all']=len(cache[k,d,g]);row[g+'_eligible']=len(subset[k,d,g])
   if row[g+'_eligible']<5:reasons.append(g+'<5')
  if not main: reasons.append('two-capture rule failed')
  row['reason']=', '.join(reasons) or 'included';elig.append(row)
 for seed in seeds:
  for k,d in pairs:
   row=dict(depth=depth,seed=seed,capture=k,disc=d,local_pair=ok[k,d],main_included=main and ok[k,d])
   for g in ['NP','AF']:
    rows=subset[k,d,g];vals=[]
    for spot,total,score,counts,mask,n in rows:
     draw=old.sample_counts(counts,depth,old.stable_rng(seed,k,spot))
     assert draw.sum()==depth and (draw<=counts).all()
     val=np.log1p(draw[mask]*(10000/depth)).sum()/n
     vals.append(val);bin_draws+=1
     if depth==100 and seed==seeds[0]:binerr.append(abs(val-float(bins.loc[spot,'sampled_program_score'])))
    row['original_'+g]=np.mean([r[2] for r in rows]) if rows else np.nan
    row['sampled_'+g]=np.mean(vals) if rows else np.nan
   for x in ['original','sampled']:row[x]=row[x+'_NP']-row[x+'_AF']
   res.append(row)
   if depth==100 and seed==seeds[0]:
    b=base.loc[d];assert b.adequate_fixed_depth_pair==ok[k,d]
    repro.append(dict(**row,prior_original=b.original_eligible_NP_minus_AF,prior_sampled=b.depth100_NP_minus_AF))
  if depth==100 and seed==seeds[0]:
   r=save('original_single_seed_reproduction.tsv',repro);z=r[r.main_included]
   assert max(binerr)<1e-9 and max(abs(r.original-r.prior_original))<1e-9 and max(abs(r.sampled-r.prior_sampled))<1e-9
   assert len(z)==7 and (z.sampled>0).sum()==6 and abs(z.original.mean()-.1794867029)<1e-9 and abs(z.sampled.mean()-.0316979897)<1e-9
   for key,val in dict(max_sampled_bin_error=max(binerr),original=z.original.mean(),sampled=z.sampled.mean(),attenuation_pct=100*(1-z.sampled.mean()/z.original.mean())).items():
    checks.append(dict(check=key,observed=val,status='PASS'))
 print(depth,ncap,main,time.monotonic()-start,flush=True)
e=save('depth_eligibility_by_structure.tsv',elig)
t=save('depth_structure_seed_results.tsv.gz',res)
def dist(x):
 x=x.dropna()
 return dict(mean=x.mean(),sd=x.std(),median=x.median(),iqr=x.quantile(.75)-x.quantile(.25),q025=x.quantile(.025),q975=x.quantile(.975),positive=int((x>0).sum()) if len(x) else np.nan,zero=int((x==0).sum()) if len(x) else np.nan,negative=int((x<0).sum()) if len(x) else np.nan)
freq=[];seedrows=[];agg=[]
for (depth,k,d),z in t.groupby(['depth','capture','disc']):
 q=z[z.local_pair].sampled
 freq.append(dict(depth=depth,capture=k,disc=d,local_pair=z.local_pair.iloc[0],main_included=z.main_included.iloc[0],n_draws=len(q),positive_frequency=(q>0).mean(),original=z.original.iloc[0] if len(q) else np.nan,**dist(q)))
for depth,z in t.groupby('depth'):
 for scope in ['MAIN',*sorted(z.capture.unique())]:
  st=e[e.depth==depth]
  if scope!='MAIN':st=st[st.capture==scope]
  local=st[st.local_pair];use=local if scope!='MAIN' else st[st.main_included]
  b=z[z.disc.isin(use.disc)]
  status='NOT_EVALUABLE' if b.empty else ('MAIN' if scope=='MAIN' else 'LOCAL_DESCRIPTIVE')
  u=b.groupby('seed')[['original','sampled']].mean().reindex(seeds)
  u['attenuation_pct']=100*(1-u.sampled/u.original.where(u.original.abs()>1e-10))
  for i,r in u.iterrows():seedrows.append(dict(depth=depth,scope=scope,status=status,n_structures=len(use),seed=i,**r.to_dict()))
  row=dict(depth=depth,scope=scope,status=status,local_pairs=len(local),used_pairs=len(use),eligible_NP=st.NP_eligible.sum(),eligible_AF=st.AF_eligible.sum(),used_NP=use.NP_eligible.sum(),used_AF=use.AF_eligible.sum(),n_draws=u.sampled.count(),original=u.original.iloc[0])
  for x in ['sampled','attenuation_pct']:row.update({x+'_'+k:v for k,v in dist(u[x]).items()})
  agg.append(row)
save('depth_structure_direction_frequency.tsv',freq);save('depth_seed_summary.tsv',seedrows);save('depth_aggregate_summary.tsv',agg)
for x in inputs:assert old.sha(x['path'])==x['sha256']
save('INPUT_MANIFEST.tsv',inputs);save('BASELINE_CHECK.tsv',checks)
print('PASS',bin_draws,'exact draws, elapsed s',time.monotonic()-start)

